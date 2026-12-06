# -*- coding: utf-8 -*-
"""torchsympy.py — Human-readable symbolic-to-tensor quadrature in PyTorch.

Drop-in, performance-equivalent counterpart of ``torchsympy.py`` reorganised for
clarity, modularity, and maintainability.

MODULE ORGANISATION
===================
1. Public Types, Exceptions, Warnings & Logging
2. Device, Dtype, Tensor & Memory Budget Utilities
3. SymPy-to-PyTorch Function Mapping (``lambdify`` Backend)
4. Quadrature Rules, Panel Grids & Anti-Aliasing Probes
5. Symbolic Structure Recognition (Separable, Shift-Invariant, Oscillatory-CVZ)
6. ``TorchExpr``: Compiled Integrand, Truncation Analysis & Quadrature Backends
7. ``TorchSymPy``: Symbolic Compiler, Fast-Path Evaluators & ``eval_numeric``
"""
from __future__ import annotations

import gc
import math
import os
import warnings
from collections import OrderedDict
from contextlib import contextmanager
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import permutations, product
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import torch
from loguru import logger
from scipy import linalg as scipy_linalg
from scipy import special as scipy_special
from sympy import (
    Add,
    Dummy,
    Eq,
    Float as SympyFloat,
    Function,
    I as sympy_I,
    Integer,
    Integral,
    Mul,
    Poly,
    Rational,
    Symbol,
    atanh,
    conjugate as sympy_conjugate,
    cos as sympy_cos,
    cosh,
    count_ops,
    diff,
    exp as sympy_exp,
    expand as sympy_expand,
    im as sympy_im,
    lambdify,
    oo,
    pi,
    re as sympy_re,
    simplify as sympy_simplify,
    sin as sympy_sin,
    sinh,
    tan,
    tanh,
)

__version__ = "0.4.0"

__all__ = [
    "ConvergenceError",
    "IntegrationResult",
    "IntegrationWarning",
    "MAX_ELEMENTS_PER_EVALUATION",
    "MEMORY_FRACTION_PER_EVALUATION",
    "TEMPORARIES_PER_EVALUATION",
    "TorchExpr",
    "TorchSymPy",
    "TruncationWarning",
    "__version__",
    "clear_caches",
    "elements_budget",
    "setup_logging",
]

QuadratureRule = Callable[..., Tuple[torch.Tensor, torch.Tensor]]


# ============================================================================
# 1. Public Types, Exceptions, Warnings & Logging
# ============================================================================


class IntegrationWarning(UserWarning):
    """Emitted when numerical integration does not meet the requested tolerance."""


class TruncationWarning(IntegrationWarning):
    """Emitted when endpoint-inset truncation error limits integration accuracy."""


class ConvergenceError(RuntimeError):
    """Raised when ``on_nonconvergence='raise'`` and integration fails to converge."""


@dataclass
class IntegrationResult:
    """Structured numerical result and convergence diagnostics for an integral.

    Attributes
    ----------
    real, imag : torch.Tensor
        Real and imaginary parts of the integral over the parameter batch.
    error_estimate : torch.Tensor
        Combined absolute error estimate (``quadrature_error + truncation_error``).
    quadrature_error : torch.Tensor
        Estimated discretization error on the computational domain.
    truncation_error : torch.Tensor or None
        Estimated error from truncating/insetting infinite endpoints, or ``None``
        for untransformed finite domains.
    converged : bool
        ``True`` iff all batch entries met tolerance without stalling, hitting
        node limits, or being dominated by endpoint truncation error.
    status : str
        ``"converged"``, ``"max_nodes_reached"``, ``"precision_stalled"``,
        ``"truncation_limited"``, or ``"fixed_grid"``.
    n_nodes : int
        Final quadrature node count (per axis, panel, or ray).
    n_evaluations : int
        Total scalar integrand evaluations performed.
    strategy : str
        ``"adaptive-gk"``, ``"separable"``, ``"shift-invariant"``,
        ``"oscillatory-cvz"``, ``"batched"``, ``"vectorized"``,
        ``"composite"``, or ``"algebraic"``.
    details : dict
        Extra strategy-specific metadata (e.g. panel counts or child results).

    Examples
    --------
    >>> import sympy as sp
    >>> from torchsympy import TorchSymPy
    >>> x = sp.Symbol("x", real=True)
    >>> texpr = TorchSymPy().torchify(
    ...     sp.Integral(1 / (1 + x**2), (x, -sp.oo, sp.oo)),
    ...     change_of_variables_method="double-exponential",
    ... )
    >>> res = texpr.integrate_adaptive(rtol=1e-10)
    >>> res.converged, res.status, round(float(res.real), 6)
    (True, 'converged', 3.141593)
    """

    real: torch.Tensor
    imag: torch.Tensor
    error_estimate: torch.Tensor
    quadrature_error: torch.Tensor
    truncation_error: Optional[torch.Tensor] = None
    converged: bool = True
    status: str = "converged"
    n_nodes: int = 0
    n_evaluations: int = 0
    strategy: str = "adaptive-gk"
    details: Dict[str, Any] = field(default_factory=dict)

    @property
    def value(self) -> torch.Tensor:
        """Complex tensor when ``imag`` has non-zero entries, otherwise ``real``.

        Examples
        --------
        >>> import torch
        >>> from torchsympy import IntegrationResult
        >>> z = torch.zeros(())
        >>> IntegrationResult(torch.tensor(2.5), z, z, z).value
        tensor(2.5000)
        >>> IntegrationResult(torch.tensor(1.0), torch.tensor(2.0), z, z).value
        tensor(1.+2.j)
        """
        if torch.any(self.imag != 0):
            return self.real + 1j * self.imag
        return self.real

    def as_tuple(self) -> Tuple[torch.Tensor, torch.Tensor]:
        """Return ``(real, imag)`` matching the tuple API.

        Examples
        --------
        >>> import torch
        >>> from torchsympy import IntegrationResult
        >>> z = torch.zeros(())
        >>> re, im = IntegrationResult(torch.tensor(3.0), z, z, z).as_tuple()
        >>> float(re), float(im)
        (3.0, 0.0)
        """
        return self.real, self.imag


def _handle_nonconvergence(
    policy: str,
    message: str,
    *,
    warning_cls=IntegrationWarning,
    stacklevel: int = 3,
) -> None:
    """Emit a Python warning, raise ``ConvergenceError``, or ignore per ``policy``.

    Examples
    --------
    >>> _handle_nonconvergence("ignore", "not converged")
    >>> try:
    ...     _handle_nonconvergence("raise", "strict failure")
    ... except ConvergenceError as exc:
    ...     print(type(exc).__name__)
    ConvergenceError
    """
    normalized = "warn" if policy is None else str(policy).strip().lower()
    if normalized not in ("warn", "raise", "ignore"):
        raise ValueError(
            f"on_nonconvergence must be 'warn', 'raise', or 'ignore'; got {policy!r}"
        )
    logger.warning(message)
    if normalized == "raise":
        raise ConvergenceError(message)
    if normalized == "warn":
        warnings.warn(message, warning_cls, stacklevel=stacklevel)


_LOG_HANDLER_ID: Optional[int] = None


def setup_logging(enable: bool = False, level: str = "INFO", *, sink=None) -> None:
    """Enable or disable loguru messages emitted by this module (silent by default).

    Examples
    --------
    >>> import sys
    >>> setup_logging(enable=True, level="WARNING", sink=sys.stderr)
    >>> setup_logging(enable=False)  # silence module logs again
    """
    global _LOG_HANDLER_ID

    if _LOG_HANDLER_ID is not None:
        try:
            logger.remove(_LOG_HANDLER_ID)
        except ValueError:
            pass
        _LOG_HANDLER_ID = None

    if not enable:
        logger.disable(__name__)
        return

    logger.enable(__name__)
    if sink is not None:
        _LOG_HANDLER_ID = logger.add(
            sink, level=level, filter=lambda record: record["name"] == __name__
        )


setup_logging(enable=False)


# ============================================================================
# 2. Device, Dtype, Tensor & Memory Budget Utilities
# ============================================================================

_COMPLEX_OF_REAL: Dict[torch.dtype, torch.dtype] = {
    torch.float16: torch.complex32,
    torch.bfloat16: torch.complex64,
    torch.float32: torch.complex64,
    torch.float64: torch.complex128,
}
_REAL_OF_COMPLEX: Dict[torch.dtype, torch.dtype] = {
    torch.complex32: torch.float16,
    torch.complex64: torch.float32,
    torch.complex128: torch.float64,
}

#: Ceiling on ``n_quadrature_points * n_parameter_values`` per evaluation (~1 GiB in float64).
MAX_ELEMENTS_PER_EVALUATION = 1 << 27

#: Fraction of currently free device memory allowed for a single evaluation chunk.
MEMORY_FRACTION_PER_EVALUATION = 0.2

#: Estimated number of live intermediate tensors during one integrand evaluation.
TEMPORARIES_PER_EVALUATION = 8


def _real_dtype(dtype: Optional[torch.dtype]) -> Optional[torch.dtype]:
    """Return the real counterpart of ``dtype`` (identity for real dtypes)."""
    return _REAL_OF_COMPLEX.get(dtype, dtype)


def _complex_dtype(dtype: Optional[torch.dtype]) -> Optional[torch.dtype]:
    """Return the complex counterpart of ``dtype`` (identity for complex dtypes)."""
    if dtype is None:
        return None
    return _COMPLEX_OF_REAL.get(dtype, dtype)


def _as_float_tensor(x: Any) -> torch.Tensor:
    """Convert ``x`` to a floating or complex tensor without float32 truncation."""
    if torch.is_tensor(x):
        if x.is_floating_point() or torch.is_complex(x):
            return x
        return x.to(torch.float64)
    if isinstance(x, complex):
        return torch.tensor(x, dtype=torch.complex128)
    if isinstance(x, (int, float)):
        return torch.tensor(float(x), dtype=torch.float64)
    tensor = torch.as_tensor(x)
    if tensor.is_floating_point() or torch.is_complex(tensor):
        return tensor
    return tensor.to(torch.float64)


def _broadcast_values(values: Any, shape: Tuple[int, ...], *, device, dtype) -> torch.Tensor:
    """Convert an integrand return value to a tensor broadcast to ``shape``."""
    if not torch.is_tensor(values):
        values = torch.as_tensor(values, device=device, dtype=dtype)
    return torch.broadcast_to(values, shape)


def _split_real_imag(
    tensor: torch.Tensor, dtype: Optional[torch.dtype] = None
) -> Tuple[torch.Tensor, torch.Tensor]:
    """Split a real or complex tensor into ``(real, imag)`` tensors.

    Examples
    --------
    >>> re, im = _split_real_imag(torch.tensor([1.0 + 2.0j, 3.0 - 4.0j]))
    >>> re.tolist(), im.tolist()
    ([1.0, 3.0], [2.0, -4.0])
    """
    if torch.is_complex(tensor):
        re_part, im_part = tensor.real, tensor.imag
        if dtype is not None:
            re_part = re_part.to(dtype)
            im_part = im_part.to(dtype)
        return re_part, im_part
    re_part = tensor.to(dtype) if dtype is not None else tensor
    return re_part, torch.zeros_like(re_part)


@contextmanager
def _temporary_default_device(device: Optional[torch.device]):
    """Temporarily set ``torch.set_default_device(device)`` for ``torchquad`` calls.

    Examples
    --------
    >>> with _temporary_default_device(torch.device("cpu")):
    ...     torch.empty(2).device.type
    'cpu'
    """
    previous_device = torch.empty(0).device
    try:
        if device is not None:
            torch.set_default_device(device)
        yield
    finally:
        torch.set_default_device(previous_device)


def _resolve_device_dtype(
    device: Optional[torch.device], dtype: Optional[torch.dtype]
) -> Tuple[torch.device, torch.dtype, torch.dtype]:
    """Resolve ``(device, compute_dtype, param_dtype)`` for standard fixed-grid rules.

    Defaults to ``float32`` on CUDA and ``float64`` on CPU when ``dtype`` is ``None``.
    """
    if device is None:
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    device = torch.device(device)
    if dtype is None:
        dtype = torch.float32 if device.type == "cuda" else torch.float64
    return device, _real_dtype(dtype), dtype


def _resolve_refined_device_dtype(
    device: Optional[torch.device], dtype: Optional[torch.dtype]
) -> Tuple[torch.device, torch.dtype, torch.dtype]:
    """Resolve ``(device, compute_dtype, param_dtype)`` for adaptive/refined solvers.

    Defaults to ``float64`` on all devices (including CUDA) so high-accuracy
    refinement tolerances (~1e-9) do not stall at single-precision round-off (~1e-6).
    """
    if device is None:
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    device = torch.device(device)
    if dtype is None:
        dtype = torch.float64
    return device, _real_dtype(dtype), dtype


def _noise_limited_tol(tol: float, dtype: torch.dtype) -> float:
    """Clamp relative tolerance ``tol`` above the rounding-noise floor of ``dtype``."""
    try:
        eps = float(torch.finfo(dtype).eps)
    except (TypeError, ValueError):
        return tol
    return max(float(tol), 32.0 * eps)


def _free_memory_bytes(device: torch.device) -> Optional[int]:
    """Query free memory on ``device`` in bytes, or ``None`` if unavailable."""
    if device.type == "cuda" and torch.cuda.is_available():
        try:
            free, _total = torch.cuda.mem_get_info(device)
            return int(free)
        except Exception:
            try:
                props = torch.cuda.get_device_properties(device)
                reserved = torch.cuda.memory_reserved(device)
                return max(0, int(props.total_memory) - int(reserved))
            except Exception:
                return None
    if device.type == "cpu":
        try:
            return int(os.sysconf("SC_AVPHYS_PAGES") * os.sysconf("SC_PAGE_SIZE"))
        except (AttributeError, ValueError, OSError):
            return None
    return None


def elements_budget(
    device=None,
    dtype: Optional[torch.dtype] = None,
    *,
    cap: Optional[int] = None,
    minimum: int = 1 << 12,
) -> int:
    """Maximum number of scalar integrand evaluations safe to compute in one chunk.

    Examples
    --------
    >>> budget = elements_budget(device="cpu", dtype=torch.float64)
    >>> (1 << 12) <= budget <= MAX_ELEMENTS_PER_EVALUATION
    True
    """
    effective_cap = MAX_ELEMENTS_PER_EVALUATION if cap is None else int(cap)
    minimum = min(minimum, effective_cap)
    resolved_device = torch.device(device) if device is not None else torch.device("cpu")

    try:
        itemsize = torch.empty(0, dtype=dtype).element_size() if dtype is not None else 8
    except (RuntimeError, TypeError):
        itemsize = 8
    bytes_per_element = max(1, 2 * itemsize * TEMPORARIES_PER_EVALUATION)

    free_bytes = _free_memory_bytes(resolved_device)
    if free_bytes is None:
        return effective_cap
    device_budget = int(free_bytes * MEMORY_FRACTION_PER_EVALUATION) // bytes_per_element
    return max(minimum, min(effective_cap, device_budget))


def _explicit_chunk_size(chunk_size_params: Any) -> Optional[int]:
    """Return a positive integer cap from ``chunk_size_params``, or ``None``."""
    if chunk_size_params is None or isinstance(chunk_size_params, (str, bool)):
        return None
    if not isinstance(chunk_size_params, (int, np.integer)):
        return None
    value = int(chunk_size_params)
    return value if value > 0 else None


def _is_out_of_memory_error(exc: BaseException) -> bool:
    """Return ``True`` if ``exc`` represents a CPU or CUDA memory allocation failure."""
    if isinstance(exc, MemoryError):
        return True
    cuda_oom = getattr(torch.cuda, "OutOfMemoryError", None)
    if cuda_oom is not None and isinstance(exc, cuda_oom):
        return True
    message = str(exc).lower()
    return any(
        phrase in message
        for phrase in (
            "out of memory",
            "can't allocate memory",
            "cannot allocate memory",
            "defaultcpuallocator",
        )
    )


def _release_memory(device: Optional[torch.device] = None) -> None:
    """Run Python GC and empty CUDA cache after a failed memory allocation."""
    gc.collect()
    if torch.cuda.is_available():
        try:
            torch.cuda.empty_cache()
        except Exception:
            pass


def _chunked_with_oom_retry(
    n_values: int,
    chunk: int,
    evaluate: Callable[[int, int], Any],
    *,
    label: str = "integrand evaluation",
    device: Optional[torch.device] = None,
) -> List[Any]:
    """Evaluate ``evaluate(start, stop)`` across ``0..n_values``, halving ``chunk`` on OOM.

    Examples
    --------
    >>> _chunked_with_oom_retry(5, 2, lambda s, e: (s, e))
    [(0, 2), (2, 4), (4, 5)]
    """
    pieces: List[Any] = []
    chunk = max(1, int(chunk))
    start = 0
    while start < n_values:
        stop = min(n_values, start + chunk)
        try:
            pieces.append(evaluate(start, stop))
        except (RuntimeError, MemoryError) as exc:
            if not _is_out_of_memory_error(exc) or chunk <= 1:
                raise
            _release_memory(device)
            chunk = max(1, chunk // 2)
            logger.warning(
                "{} ran out of memory; retrying with chunks of {} values", label, chunk
            )
            continue
        start = stop
    return pieces


# ============================================================================
# 3. SymPy-to-PyTorch Function Mapping (`lambdify` Backend)
# ============================================================================


def _scalar_safe_unary(torch_fn: Callable, math_fn: Callable) -> Callable:
    """Apply ``math_fn`` to plain Python numbers and ``torch_fn`` to tensors.

    SymPy's ``lambdify`` emits calls like ``exp(-2)`` on constant prefactors,
    which ``torch.exp`` rejects because PyTorch unary ops require tensor inputs.
    """

    def wrapper(x: Any):
        if isinstance(x, (int, float)) and not isinstance(x, bool):
            return math_fn(float(x))
        return torch_fn(_as_float_tensor(x))

    return wrapper


def _torch_sqrt(x: Any):
    """Square root supporting non-negative Python floats, real tensors, and complex inputs."""
    if isinstance(x, (int, float)) and not isinstance(x, bool) and x >= 0:
        return math.sqrt(float(x))
    return torch.sqrt(_as_float_tensor(x))


def _torch_erf(x: Any) -> Any:
    """Error function supporting real PyTorch tensors with SciPy fallback for complex/scalar."""
    if torch.is_tensor(x):
        if torch.is_complex(x):
            out = scipy_special.erf(x.detach().cpu().numpy())
            return torch.as_tensor(out, device=x.device, dtype=x.dtype)
        return torch.erf(_as_float_tensor(x))
    return scipy_special.erf(x)


def _torch_erfc(x: Any) -> Any:
    """Complementary error function supporting real tensors and complex fallback."""
    if torch.is_tensor(x):
        if torch.is_complex(x):
            out = scipy_special.erfc(x.detach().cpu().numpy())
            return torch.as_tensor(out, device=x.device, dtype=x.dtype)
        return torch.erfc(_as_float_tensor(x))
    return scipy_special.erfc(x)


def _torch_gamma(x: Any) -> Any:
    """Differentiable Gamma function valid for positive, negative, and complex inputs.

    Uses Euler's reflection formula ``Gamma(x) = pi / (sin(pi*x) * Gamma(1 - x))``
    for ``x <= 0`` with masked branches so ``torch.where`` gradients stay finite.

    Examples
    --------
    >>> pts = torch.tensor([-0.5, 0.5, 4.0], dtype=torch.float64, requires_grad=True)
    >>> out = _torch_gamma(pts)
    >>> [round(v, 5) for v in out.tolist()]
    [-3.54491, 1.77245, 6.0]
    >>> out.sum().backward()
    >>> bool(torch.all(torch.isfinite(pts.grad)))
    True
    """
    if not torch.is_tensor(x):
        return scipy_special.gamma(x)
    if torch.is_complex(x):
        out = scipy_special.gamma(x.detach().cpu().numpy())
        return torch.as_tensor(out, device=x.device, dtype=x.dtype)

    x_f = _as_float_tensor(x)
    is_positive = x_f > 0
    safe_pos = torch.where(is_positive, x_f, torch.ones_like(x_f))
    safe_neg = torch.where(is_positive, torch.ones_like(x_f), 1.0 - x_f)
    gamma_pos = torch.exp(torch.lgamma(safe_pos))
    gamma_neg = math.pi / (torch.sin(math.pi * x_f) * torch.exp(torch.lgamma(safe_neg)))
    return torch.where(is_positive, gamma_pos, gamma_neg)


def _torch_heaviside(x: Any, value_at_zero: Any = 0.0) -> torch.Tensor:
    """Heaviside step function accepting SymPy's optional ``value_at_zero`` argument.

    Examples
    --------
    >>> _torch_heaviside(torch.tensor([-1.0, 0.0, 2.0]), 0.5).tolist()
    [0.0, 0.5, 1.0]
    """
    x_f = _as_float_tensor(x)
    if torch.is_tensor(value_at_zero):
        zero_vals = value_at_zero.to(device=x_f.device, dtype=x_f.dtype)
        zero_vals = (
            zero_vals.expand_as(x_f)
            if zero_vals.ndim
            else torch.full_like(x_f, float(zero_vals))
        )
    else:
        zero_vals = torch.full_like(x_f, float(value_at_zero))
    return torch.heaviside(x_f, zero_vals)


@lru_cache(maxsize=1)
def _default_module_mapping() -> Dict[str, Any]:
    """Cached SymPy-to-PyTorch operation dictionary passed to ``lambdify``.

    Examples
    --------
    >>> import sympy as sp
    >>> x = sp.Symbol("x", real=True)
    >>> fn = sp.lambdify(x, sp.exp(-2) * sp.cos(x), modules=[_default_module_mapping()])
    >>> round(float(fn(torch.tensor(0.0, dtype=torch.float64))), 6)
    0.135335
    """
    return {
        # Trigonometric
        "sin": _scalar_safe_unary(torch.sin, math.sin),
        "cos": _scalar_safe_unary(torch.cos, math.cos),
        "tan": _scalar_safe_unary(torch.tan, math.tan),
        "asin": _scalar_safe_unary(torch.asin, math.asin),
        "acos": _scalar_safe_unary(torch.acos, math.acos),
        "atan": _scalar_safe_unary(torch.atan, math.atan),
        "atan2": torch.atan2,
        # Hyperbolic
        "sinh": _scalar_safe_unary(torch.sinh, math.sinh),
        "cosh": _scalar_safe_unary(torch.cosh, math.cosh),
        "tanh": _scalar_safe_unary(torch.tanh, math.tanh),
        "asinh": _scalar_safe_unary(torch.asinh, math.asinh),
        "acosh": _scalar_safe_unary(torch.acosh, math.acosh),
        "atanh": _scalar_safe_unary(torch.atanh, math.atanh),
        # Exponentials & logarithms
        "exp": _scalar_safe_unary(torch.exp, math.exp),
        "log": _scalar_safe_unary(torch.log, math.log),
        "ln": _scalar_safe_unary(torch.log, math.log),
        "log10": _scalar_safe_unary(torch.log10, math.log10),
        "log2": _scalar_safe_unary(torch.log2, math.log2),
        "expm1": _scalar_safe_unary(torch.expm1, math.expm1),
        "log1p": _scalar_safe_unary(torch.log1p, math.log1p),
        # Special functions
        "erf": _torch_erf,
        "erfc": _torch_erfc,
        "gamma": _torch_gamma,
        "loggamma": _scalar_safe_unary(torch.lgamma, math.lgamma),
        # Roots & powers
        "sqrt": _torch_sqrt,
        "Pow": torch.pow,
        # Complex operations
        "conjugate": torch.conj,
        "conj": torch.conj,
        "re": torch.real,
        "im": torch.imag,
        "arg": torch.angle,
        # Piecewise & rounding
        "Abs": _scalar_safe_unary(torch.abs, abs),
        "sign": torch.sign,
        "floor": _scalar_safe_unary(torch.floor, math.floor),
        "ceiling": _scalar_safe_unary(torch.ceil, math.ceil),
        "Min": torch.minimum,
        "Max": torch.maximum,
        "Heaviside": _torch_heaviside,
        # Mathematical constants
        "pi": math.pi,
        "E": math.e,
    }


# ============================================================================
# 4. Quadrature Rules, Panel Grids & Anti-Aliasing Probes
# ============================================================================

_RULE_ALIASES: Dict[str, str] = {
    "simpson": "simpson",
    "trapezoid": "trapezoid",
    "trapezoidal": "trapezoid",
    "gauss-legendre": "gauss-legendre",
    "gauss_legendre": "gauss-legendre",
    "legendre": "gauss-legendre",
    "gauss-kronrod": "gauss-kronrod",
    "gauss_kronrod": "gauss-kronrod",
    "kronrod": "gauss-kronrod",
    "gk": "gauss-kronrod",
}

_GRID_CACHE: "OrderedDict[Any, Tuple[int, Callable]]" = OrderedDict()
_GRID_CACHE_MAXSIZE = 4
_GRID_CACHE_MAX_ELEMENTS = 1 << 23

_GOLDEN_CONJUGATE = 0.6180339887498949


@lru_cache(maxsize=64)
def _legendre_nodes_weights(n: int) -> Tuple[np.ndarray, np.ndarray]:
    """Gauss–Legendre nodes and weights on ``[-1, 1]`` via SciPy's Newton solver.

    Examples
    --------
    >>> nodes, weights = _legendre_nodes_weights(5)
    >>> round(float(np.sum(weights * nodes**4)), 12)  # exact 2/5 = 0.4
    0.4
    """
    nodes, weights = scipy_special.roots_legendre(n)
    return np.asarray(nodes, dtype=np.float64), np.asarray(weights, dtype=np.float64)


@lru_cache(maxsize=32)
def _gauss_kronrod_nodes_weights(
    n_gauss: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Embedded Gauss–Kronrod ``(nodes_k, weights_k, weights_g_padded)`` on ``[-1, 1]``.

    Implements Laurie's (1997) Jacobi–Kronrod algorithm to build the
    ``(2*n_gauss + 1)``-point Kronrod rule embedding the ``n_gauss``-point
    Gauss–Legendre rule at odd indices ``1, 3, ..., 2*n_gauss - 1``.

    Examples
    --------
    >>> xk, wk, wg = _gauss_kronrod_nodes_weights(7)  # G7-K15 pair
    >>> len(xk), round(float(np.sum(wk * xk**20)), 12)  # exact 2/21
    (15, 0.095238095238)
    """
    n = int(n_gauss)
    if n < 1:
        raise ValueError(f"Gauss-Kronrod requires n_gauss >= 1; got {n}")

    # Recurrence coefficients of monic Legendre polynomials on [-1, 1]
    size = 2 * n + 2
    diag_a = np.zeros(size, dtype=np.float64)
    idx = np.arange(1, size, dtype=np.float64)
    subdiag_b = np.concatenate(([2.0], idx ** 2 / (4.0 * idx ** 2 - 1.0)))

    # Phase 1: mixed-moment recurrence up to index n - 2
    s = np.zeros(n // 2 + 2, dtype=np.float64)
    t = np.zeros(n // 2 + 2, dtype=np.float64)
    t[1] = subdiag_b[n + 1]

    for m in range(n - 1):
        acc = 0.0
        for k in range((m + 1) // 2, -1, -1):
            ell = m - k
            acc += (
                (diag_a[k + n + 1] - diag_a[ell]) * t[k + 1]
                + subdiag_b[k + n + 1] * s[k]
                - subdiag_b[ell] * s[k + 1]
            )
            s[k + 1] = acc
        s, t = t, s

    for j in range(n // 2, -1, -1):
        s[j + 1] = s[j]

    # Phase 2: extend Jacobi–Kronrod tridiagonal entries from n - 1 to 2*n
    for m in range(n - 1, 2 * n - 2):
        acc = 0.0
        j = 0
        for k in range(m + 1 - n, (m - 1) // 2 + 1):
            ell = m - k
            j = n - 1 - ell
            acc -= (
                (diag_a[k + n + 1] - diag_a[ell]) * t[j + 1]
                + subdiag_b[k + n + 1] * s[j + 1]
                - subdiag_b[ell] * s[j + 2]
            )
            s[j + 1] = acc
        k = (m + 1) // 2
        if m % 2 == 0:
            diag_a[k + n + 1] = (
                diag_a[k] + (s[j + 1] - subdiag_b[k + n + 1] * s[j + 2]) / t[j + 2]
            )
        else:
            subdiag_b[k + n + 1] = s[j + 1] / s[j + 2]
        s, t = t, s

    diag_a[2 * n] = diag_a[n - 1] - subdiag_b[2 * n] * s[1] / t[1]

    # Phase 3: Golub–Welsch symmetric tridiagonal eigendecomposition
    if np.any(subdiag_b[1 : 2 * n + 1] <= 0):
        raise ValueError(f"Real Gauss-Kronrod extension failed for n_gauss={n}")
    eigvals, eigvecs = scipy_linalg.eigh_tridiagonal(
        diag_a[: 2 * n + 1], np.sqrt(subdiag_b[1 : 2 * n + 1])
    )
    order = np.argsort(eigvals)
    nodes_k = np.asarray(eigvals[order], dtype=np.float64)
    weights_k = np.asarray(2.0 * eigvecs[0, order] ** 2, dtype=np.float64)

    _, weights_g_raw = _legendre_nodes_weights(n)
    weights_g = np.zeros_like(weights_k)
    weights_g[1::2] = weights_g_raw
    return nodes_k, weights_k, weights_g


@lru_cache(maxsize=32)
def _cvz_weights(n_terms: int) -> np.ndarray:
    """Cohen–Villegas–Zagier (2000) convergence-acceleration weights for alternating series.

    Examples
    --------
    Accelerate Leibniz's series ``sum_{k>=0} (-1)^k / (2k + 1) = pi / 4`` using 20 terms:

    >>> k = np.arange(20, dtype=np.float64)
    >>> terms = ((-1.0) ** k) / (2.0 * k + 1.0)
    >>> round(abs(float(np.dot(_cvz_weights(20), terms)) - math.pi / 4), 15) == 0.0
    True
    """
    n = int(n_terms)
    if n < 2:
        return np.ones(max(1, n), dtype=np.float64)

    n_safe = min(n, 64)
    d = (3.0 + math.sqrt(8.0)) ** n_safe
    d = 0.5 * (d + 1.0 / d)
    b = -1.0
    c = -d
    weights = np.zeros(n, dtype=np.float64)
    for k in range(n_safe):
        c = b - c
        weights[k] = ((-1.0) ** k) * (c / d)
        b = 2.0 * (k + n_safe) * (k - n_safe) * b / ((2.0 * k + 1.0) * (k + 1.0))
    return weights


@lru_cache(maxsize=256)
def _cached_gk_pair(
    a: float, b: float, n_gauss: int, device: torch.device, dtype: torch.dtype
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Cached ``(coords, weights_k, weights_g)`` for $(G_n, K_{2n+1})$ on ``[a, b]``.

    Examples
    --------
    >>> xk, wk, wg = _cached_gk_pair(0.0, 2.0, 7, torch.device("cpu"), torch.float64)
    >>> xk.numel(), round(float((wk * xk**2).sum()), 12)  # int_0^2 x^2 dx = 8/3
    (15, 2.666666666667)
    """
    nodes_k, weights_k, weights_g = _gauss_kronrod_nodes_weights(int(n_gauss))
    nodes_t = torch.as_tensor(nodes_k, device=device, dtype=dtype)
    wk_t = torch.as_tensor(weights_k, device=device, dtype=dtype)
    wg_t = torch.as_tensor(weights_g, device=device, dtype=dtype)
    half = 0.5 * (b - a)
    mid = 0.5 * (b + a)
    return half * nodes_t + mid, half * wk_t, half * wg_t


@lru_cache(maxsize=256)
def _cached_rule(
    name: str, a: float, b: float, n: int, device: torch.device, dtype: torch.dtype
) -> Tuple[torch.Tensor, torch.Tensor]:
    """Cached read-only ``(coords, weights)`` on ``[a, b]`` for built-in rules.

    Examples
    --------
    >>> pts, w = _cached_rule("simpson", 0.0, 1.0, 11, torch.device("cpu"), torch.float64)
    >>> round(float((w * pts**3).sum()), 12)  # int_0^1 x^3 dx = 0.25
    0.25
    """
    if name == "simpson":
        if n < 3 or n % 2 == 0:
            raise ValueError(f"Simpson rule requires odd N>=3; got N={n}")
        coords = torch.linspace(a, b, n, device=device, dtype=dtype)
        weights = torch.ones(n, device=device, dtype=dtype)
        weights[1:-1:2] = 4.0
        weights[2:-1:2] = 2.0
        weights *= (b - a) / (n - 1) / 3.0
        return coords, weights

    if name == "trapezoid":
        if n < 2:
            raise ValueError(f"Trapezoid rule requires N>=2; got N={n}")
        coords = torch.linspace(a, b, n, device=device, dtype=dtype)
        weights = torch.ones(n, device=device, dtype=dtype)
        weights[0] = 0.5
        weights[-1] = 0.5
        weights *= (b - a) / (n - 1)
        return coords, weights

    if name == "gauss-legendre":
        if n < 1:
            raise ValueError(f"Gauss-Legendre rule requires N>=1; got N={n}")
        nodes, weights = _legendre_nodes_weights(n)
        nodes_t = torch.as_tensor(nodes, device=device, dtype=dtype)
        weights_t = torch.as_tensor(weights, device=device, dtype=dtype)
        half, mid = 0.5 * (b - a), 0.5 * (b + a)
        return half * nodes_t + mid, half * weights_t

    if name == "gauss-kronrod":
        if n < 3 or n % 2 == 0:
            raise ValueError(
                f"Gauss-Kronrod rule requires odd N = 2*n_gauss + 1 >= 3; got N={n}"
            )
        coords, weights_k, _ = _cached_gk_pair(a, b, (n - 1) // 2, device, dtype)
        return coords, weights_k

    raise ValueError(f"Unknown quadrature rule: {name}")


def clear_caches() -> None:
    """Clear all cached quadrature nodes, tensor-product grids, and compiled callables.

    Examples
    --------
    >>> clear_caches()
    """
    _cached_rule.cache_clear()
    _cached_gk_pair.cache_clear()
    _legendre_nodes_weights.cache_clear()
    _gauss_kronrod_nodes_weights.cache_clear()
    _cvz_weights.cache_clear()
    _default_module_mapping.cache_clear()
    _GRID_CACHE.clear()
    TorchSymPy._lambdify_cache.clear()


def _panel_boundaries(corners: np.ndarray, tol: float = 1e-15):
    """Deduplicate panel corner coordinates within relative tolerance ``tol``."""
    scale = max(1.0, float(np.abs(corners).max()) if corners.size else 1.0)
    step = tol * scale
    rounded = np.round(corners / step) * step
    return np.unique(rounded, return_inverse=True)


def _panel_nodes_weights(boundaries: torch.Tensor, n_nodes: int):
    """Map ``n_nodes`` Gauss–Legendre points onto each panel in ``boundaries``."""
    ref_nodes, ref_weights = _legendre_nodes_weights(n_nodes)
    nodes = torch.as_tensor(ref_nodes, device=boundaries.device, dtype=boundaries.dtype)
    weights = torch.as_tensor(ref_weights, device=boundaries.device, dtype=boundaries.dtype)
    lower, upper = boundaries[:-1], boundaries[1:]
    mid = 0.5 * (lower + upper)
    half = 0.5 * (upper - lower)
    return (
        mid.unsqueeze(1) + half.unsqueeze(1) * nodes.unsqueeze(0),
        half.unsqueeze(1) * weights.unsqueeze(0),
    )


def _panel_gk_nodes_weights(boundaries: torch.Tensor, n_gauss: int):
    """Map embedded $(G_n, K_{2n+1})$ nodes and weights onto each panel in ``boundaries``."""
    ref_nodes, ref_wk, ref_wg = _gauss_kronrod_nodes_weights(int(n_gauss))
    nodes = torch.as_tensor(ref_nodes, device=boundaries.device, dtype=boundaries.dtype)
    wk = torch.as_tensor(ref_wk, device=boundaries.device, dtype=boundaries.dtype)
    wg = torch.as_tensor(ref_wg, device=boundaries.device, dtype=boundaries.dtype)
    lower, upper = boundaries[:-1], boundaries[1:]
    mid = 0.5 * (lower + upper)
    half = 0.5 * (upper - lower)
    return (
        mid.unsqueeze(1) + half.unsqueeze(1) * nodes.unsqueeze(0),
        half.unsqueeze(1) * wk.unsqueeze(0),
        half.unsqueeze(1) * wg.unsqueeze(0),
    )


def _golden_quasi_uniform_points(
    lower: float,
    upper: float,
    n_probe: int,
    *,
    device: torch.device,
    dtype: torch.dtype,
) -> torch.Tensor:
    """Stratified probe points jittered by the Golden ratio to avoid lattice aliasing.

    Examples
    --------
    >>> pts = _golden_quasi_uniform_points(0.0, 1.0, 8, device=torch.device("cpu"), dtype=torch.float64)
    >>> pts.numel(), bool(torch.all((pts > 0.0) & (pts < 1.0)))
    (8, True)
    """
    idx = torch.arange(1, n_probe + 1, device=device, dtype=dtype)
    jitter = torch.remainder(idx * _GOLDEN_CONJUGATE, 1.0) - 0.5
    unit_pts = (idx - 0.5 + 0.3 * jitter) / n_probe
    sorted_pts, _ = torch.sort(float(lower) + (float(upper) - float(lower)) * unit_pts)
    return sorted_pts


def _count_sign_flips(values_2d: torch.Tensor, *, include_imag: bool = True) -> int:
    """Maximum number of sign changes along axis 0 across parameter columns."""
    real_part = values_2d.real if torch.is_complex(values_2d) else values_2d
    flips = int(torch.max((real_part[:-1] * real_part[1:] < 0).sum(dim=0)).item())
    if include_imag and torch.is_complex(values_2d):
        imag_part = values_2d.imag
        imag_flips = int(torch.max((imag_part[:-1] * imag_part[1:] < 0).sum(dim=0)).item())
        flips = max(flips, imag_flips)
    return flips


def _apply_golden_panel_guard(
    gk_err: torch.Tensor,
    eval_probe_fn: Callable[[torch.Tensor], torch.Tensor],
    boundaries: torch.Tensor,
    sample_b: int,
    *,
    dtype: torch.dtype,
) -> Tuple[torch.Tensor, int]:
    """Inflate ``gk_err`` if an incommensurate Golden-ratio probe detects aliasing."""
    lows, highs = boundaries[:-1], boundaries[1:]
    n_panels = int(lows.numel())
    golden_pts = lows + _GOLDEN_CONJUGATE * (highs - lows)
    mid_pts = 0.5 * (lows + highs)

    golden_vals = eval_probe_fn(golden_pts)
    mid_vals = eval_probe_fn(mid_pts)
    panel_widths = (highs - lows).unsqueeze(1)
    probe_anomaly = (panel_widths * torch.abs(golden_vals - mid_vals)).max()

    if float(gk_err.max().item()) < 1e-3 * float(probe_anomaly.item()):
        gk_err = torch.maximum(gk_err, 0.1 * probe_anomaly.to(dtype))
    return gk_err, 2 * n_panels * sample_b


def _is_precision_stalled(
    cur_rel: float, prev_rel: Optional[float], eps_mach: float
) -> bool:
    """Return ``True`` only when relative error stagnates near machine round-off."""
    return (
        prev_rel is not None
        and cur_rel <= 1e4 * eps_mach
        and cur_rel >= 0.5 * prev_rel
    )


# ============================================================================
# 5. Symbolic Structure Recognition (Fast-Path Planners)
# ============================================================================

SEPARABLE_START_NODES = 2 ** 11 + 1
SEPARABLE_MAX_NODES = 2 ** 21 + 1
SEPARABLE_TOL = 1e-9

SHIFT_INVARIANT_START_NODES = 8
SHIFT_INVARIANT_MAX_NODES = 1024
SHIFT_INVARIANT_TOL = 1e-9
SHIFT_INVARIANT_MAX_OPS = 200
SHIFT_INVARIANT_BREAKPOINT_TOL = 1e-15

OSCILLATORY_INF_TOL = 1e-11
OSCILLATORY_INF_START_PANELS = 24
OSCILLATORY_INF_MAX_PANELS = 64
OSCILLATORY_INF_GK_GAUSS = 15  # G15-K31 (31 nodes per half-period)


def _is_finite_bound(bound) -> bool:
    """Return ``True`` when ``bound`` evaluates to a concrete finite float."""
    if bound in (oo, -oo):
        return False
    try:
        return math.isfinite(float(bound))
    except (TypeError, ValueError):
        return False


def _is_real_valued(expr) -> bool:
    """Conservative syntactic check that ``expr`` is real for real symbol values."""
    return not expr.has(sympy_I, sympy_re, sympy_im, sympy_conjugate)


def _split_additive_by_vars(expr, variables):
    """Decompose ``expr`` into ``(const_part, {var: var_part})`` if additively separable."""
    parts: Dict[Symbol, List[Any]] = {var: [] for var in variables}
    constant_terms: List[Any] = []
    for term in Add.make_args(sympy_expand(expr)):
        involved = [var for var in variables if term.has(var)]
        if not involved:
            constant_terms.append(term)
        elif len(involved) == 1:
            parts[involved[0]].append(term)
        else:
            return None
    return Add(*constant_terms), {var: Add(*terms) for var, terms in parts.items()}


def _extract_linear_phase(arg_expr, variable: Symbol) -> Optional[Tuple[Any, Any]]:
    """Return ``(omega, phase0)`` when ``arg_expr == omega * variable + phase0`` is real."""
    expanded = sympy_expand(arg_expr)
    omega = diff(expanded, variable)
    if omega == 0 or omega.has(variable):
        return None
    phase0 = sympy_expand(expanded - omega * variable)
    if phase0.has(variable):
        return None
    if not (_is_real_valued(omega) and _is_real_valued(phase0)):
        return None
    return omega, phase0


def _prepare_real_param_batch(
    free_symbols: Sequence[Symbol],
    params_list: Sequence[Any],
    *,
    device: torch.device,
    dtype: torch.dtype,
) -> Optional[Tuple[Dict[Symbol, torch.Tensor], Tuple[int, ...], int, Dict[Symbol, torch.Tensor]]]:
    """Convert real parameter inputs into broadcast-aligned 1D tensors.

    Returns ``(tensors, batch_shape, n_values, flat_tensors)``, or ``None`` if any
    parameter is complex-valued (in which case fast paths defer to general solvers).
    """
    tensors: Dict[Symbol, torch.Tensor] = {}
    for symbol, value in zip(free_symbols, params_list):
        tensor = value if torch.is_tensor(value) else torch.as_tensor(np.asarray(value))
        if torch.is_complex(tensor):
            return None
        tensors[symbol] = tensor.to(device=device, dtype=dtype)

    shapes = [tuple(t.shape) for t in tensors.values() if t.ndim > 0]
    batch_shape = tuple(torch.broadcast_shapes(*shapes)) if shapes else ()
    n_values = int(np.prod(batch_shape)) if batch_shape else 1
    flat = {
        sym: torch.broadcast_to(t, batch_shape).reshape(-1) if batch_shape else t.reshape(1)
        for sym, t in tensors.items()
    }
    return tensors, batch_shape, n_values, flat


# --- 5A. Separable multi-dimensional oscillatory integrals ---


@dataclass
class _SeparableFactor:
    """Single 1D factor ``Int_{lower}^{upper} amplitude * exp(i * phase) d(variable)``."""

    variable: Symbol
    lower: float
    upper: float
    amplitude: Any
    phase: Any


@dataclass
class _SeparablePlan:
    """Factorised representation of a separable multi-dimensional integral."""

    coeff: Any
    const_phase: Any
    factors: List[_SeparableFactor]
    trig: Optional[str]
    outer: Optional[str]


def _separable_plan(integral: Integral) -> Optional[_SeparablePlan]:
    """Factorise ``integral`` into independent 1D integrals when additively/multiplicatively separable.

    Examples
    --------
    >>> import sympy as sp
    >>> x, y, k = sp.symbols("x y k", real=True)
    >>> plan = _separable_plan(sp.Integral(sp.cos(k * (x**2 + y**2)), (x, -1, 1), (y, -1, 1)))
    >>> len(plan.factors), plan.trig
    (2, 'cos')
    """
    limits = list(integral.limits)
    if not limits:
        return None

    variables: List[Symbol] = []
    bounds: Dict[Symbol, Tuple[float, float]] = {}
    for limit in limits:
        if len(limit) != 3:
            return None
        variable, lower, upper = limit
        if not (_is_finite_bound(lower) and _is_finite_bound(upper)):
            return None
        variables.append(variable)
        bounds[variable] = (float(lower), float(upper))

    function = integral.function
    if function.has(Integral):
        return None

    outer: Optional[str] = None
    if isinstance(function, sympy_re):
        outer, function = "re", function.args[0]
    elif isinstance(function, sympy_im):
        outer, function = "im", function.args[0]

    amplitudes: Dict[Symbol, List[Any]] = {var: [] for var in variables}
    phases: Dict[Symbol, Any] = {var: Integer(0) for var in variables}
    coeff_factors: List[Any] = []
    const_phase: Any = Integer(0)
    trig: Optional[str] = None

    for factor in Mul.make_args(function):
        involved = [var for var in variables if factor.has(var)]
        if not involved:
            coeff_factors.append(factor)
            continue

        if isinstance(factor, (sympy_cos, sympy_sin)):
            if trig is not None:
                return None
            split = _split_additive_by_vars(factor.args[0], variables)
            if split is None:
                return None
            const_phase, phases = split
            if not all(_is_real_valued(part) for part in (const_phase, *phases.values())):
                return None
            trig = "cos" if isinstance(factor, sympy_cos) else "sin"
            continue

        if isinstance(factor, sympy_exp):
            split = _split_additive_by_vars(factor.args[0], variables)
            if split is None:
                return None
            const_part, var_parts = split
            if const_part != 0:
                coeff_factors.append(sympy_exp(const_part))
            for var, part in var_parts.items():
                if part != 0:
                    amplitudes[var].append(sympy_exp(part))
            continue

        if len(involved) != 1:
            return None
        amplitudes[involved[0]].append(factor)

    factors = [
        _SeparableFactor(
            variable=var,
            lower=bounds[var][0],
            upper=bounds[var][1],
            amplitude=Mul(*amplitudes[var]) if amplitudes[var] else Integer(1),
            phase=phases[var],
        )
        for var in variables
    ]
    coeff = Mul(*coeff_factors) if coeff_factors else Integer(1)

    if trig is not None:
        cofactors = [coeff] + [f.amplitude for f in factors]
        if not all(_is_real_valued(c) for c in cofactors):
            return None

    return _SeparablePlan(
        coeff=coeff, const_phase=const_phase, factors=factors, trig=trig, outer=outer
    )


# --- 5B. Shift-invariant (convolution) 1D/2D integrals ---


@dataclass
class _ShiftAxis:
    """Difference-coordinate mapping ``coordinate = sign * (parameter - variable)``."""

    variable: Symbol
    parameter: Symbol
    coordinate: Symbol
    sign: int
    offset_lower: float
    offset_upper: float


@dataclass
class _ShiftInvariantPlan:
    """Convolution representation ``Int h(p1 - v1, p2 - v2) dv1 dv2``."""

    kernel: Any
    axes: List[_ShiftAxis]


def _shift_invariant_plan(integral: Integral, parameters) -> Optional[_ShiftInvariantPlan]:
    """Recognise 1D/2D finite-domain difference-kernel (convolution) integrals.

    Examples
    --------
    >>> import sympy as sp
    >>> x0, X = sp.symbols("x0 X", real=True)
    >>> plan = _shift_invariant_plan(sp.Integral(sp.cos((X - x0)**2 + 1) / ((X - x0)**2 + 1), (x0, -1, 1)), [X])
    >>> len(plan.axes), plan.axes[0].parameter
    (1, X)
    """
    limits = list(integral.limits)
    if not 1 <= len(limits) <= 2:
        return None

    variables: List[Symbol] = []
    bounds: List[Tuple[float, float]] = []
    for limit in limits:
        if len(limit) != 3:
            return None
        variable, lower, upper = limit
        if not (_is_finite_bound(lower) and _is_finite_bound(upper)):
            return None
        variables.append(variable)
        bounds.append((float(lower), float(upper)))

    function = integral.function
    if function.has(Integral):
        return None

    candidates = [
        sym for sym in parameters if function.has(sym) and sym not in variables
    ]
    if len(candidates) < len(variables) or len(candidates) > 4:
        return None

    for assignment in permutations(candidates, len(variables)):
        for signs in product((1, -1), repeat=len(variables)):
            substitution = {}
            coordinates = []
            for variable, parameter, sign in zip(variables, assignment, signs):
                coord = Dummy("u_" + variable.name, real=True)
                coordinates.append(coord)
                substitution[variable] = parameter - coord if sign > 0 else parameter + coord

            kernel = function.subs(substitution, simultaneous=True)
            if any(kernel.has(param) for param in assignment):
                kernel = sympy_expand(kernel)
            if any(kernel.has(param) for param in assignment):
                if count_ops(kernel) > SHIFT_INVARIANT_MAX_OPS:
                    continue
                kernel = sympy_simplify(kernel)
                if any(kernel.has(param) for param in assignment):
                    continue

            axes = []
            for variable, parameter, sign, coord, (lower, upper) in zip(
                variables, assignment, signs, coordinates, bounds
            ):
                offsets = (-upper, -lower) if sign > 0 else (lower, upper)
                axes.append(
                    _ShiftAxis(
                        variable=variable,
                        parameter=parameter,
                        coordinate=coord,
                        sign=sign,
                        offset_lower=offsets[0],
                        offset_upper=offsets[1],
                    )
                )
            return _ShiftInvariantPlan(kernel=kernel, axes=axes)
    return None


# --- 5C. Oscillatory infinite-domain 1D integrals (CVZ acceleration) ---


@dataclass
class _OscillatoryInfinitePlan:
    """1D infinite/semi-infinite integral ``Int envelope(x) * trig(omega*x + phase0) dx``."""

    variable: Symbol
    lower: Any
    upper: Any
    envelope: Any
    omega: Any
    phase0: Any
    kind: str  # "sin", "cos", or "exp_i"
    outer: Optional[str] = None


def _oscillatory_infinite_plan(integral: Integral) -> Optional[_OscillatoryInfinitePlan]:
    """Recognise 1D infinite/semi-infinite integrals with a linear harmonic factor.

    Examples
    --------
    >>> import sympy as sp
    >>> x, p = sp.symbols("x p", real=True)
    >>> plan = _oscillatory_infinite_plan(sp.Integral(sp.cos(p * x) / sp.sqrt(x**2 + 1), (x, 0, sp.oo)))
    >>> plan.kind, plan.omega
    ('cos', p)
    """
    limits = list(integral.limits)
    if len(limits) != 1 or len(limits[0]) != 3:
        return None
    variable, lower, upper = limits[0]
    lower_inf = lower in (-oo, oo)
    upper_inf = upper in (-oo, oo)
    if not (lower_inf or upper_inf) or lower == upper:
        return None
    if not lower_inf and not _is_finite_bound(lower):
        return None
    if not upper_inf and not _is_finite_bound(upper):
        return None

    function = integral.function
    if function.has(Integral):
        return None

    outer: Optional[str] = None
    if isinstance(function, sympy_re):
        outer, function = "re", function.args[0]
    elif isinstance(function, sympy_im):
        outer, function = "im", function.args[0]

    envelope_factors: List[Any] = []
    osc_kind: Optional[str] = None
    omega_expr: Any = None
    phase0_expr: Any = Integer(0)

    for factor in Mul.make_args(function):
        if not factor.has(variable):
            envelope_factors.append(factor)
            continue

        if osc_kind is None and isinstance(factor, (sympy_sin, sympy_cos)):
            linear = _extract_linear_phase(factor.args[0], variable)
            if linear is not None:
                osc_kind = "sin" if isinstance(factor, sympy_sin) else "cos"
                omega_expr, phase0_expr = linear
                continue

        if osc_kind is None and isinstance(factor, sympy_exp):
            imag_candidate = sympy_expand(-sympy_I * sympy_expand(factor.args[0]))
            if _is_real_valued(imag_candidate):
                linear = _extract_linear_phase(imag_candidate, variable)
                if linear is not None:
                    osc_kind = "exp_i"
                    omega_expr, phase0_expr = linear
                    continue

        if factor.has(sympy_sin, sympy_cos, tan):
            return None
        envelope_factors.append(factor)

    if osc_kind is None:
        return None

    envelope = Mul(*envelope_factors) if envelope_factors else Integer(1)
    if osc_kind in ("sin", "cos") and not _is_real_valued(envelope):
        return None

    return _OscillatoryInfinitePlan(
        variable=variable,
        lower=lower,
        upper=upper,
        envelope=envelope,
        omega=omega_expr,
        phase0=phase0_expr,
        kind=osc_kind,
        outer=outer,
    )


# ============================================================================
# 6. `TorchExpr`: Compiled Integrand, Truncation Analysis & Quadrature Backends
# ============================================================================


@dataclass
class TorchExpr:
    """Compiled PyTorch integrand paired with its finite integration domain.

    Returned by :meth:`TorchSymPy.torchify` (when integration limits are given)
    and :meth:`TorchSymPy.torchify_callable`.

    Examples
    --------
    >>> import sympy as sp, torch
    >>> from torchsympy import TorchSymPy
    >>> x, a = sp.symbols("x a", real=True)
    >>> texpr = TorchSymPy().torchify(sp.Integral(sp.exp(-a * x), (x, 0, 1)))
    >>> re, im = texpr.torch_integrate_batched(
    ...     params_values=torch.tensor([[1.0], [2.0]], dtype=torch.float64),
    ...     method="gauss-legendre",
    ...     N=21,
    ... )
    >>> [round(v, 6) for v in re.tolist()]
    [0.632121, 0.432332]
    """

    func: Callable
    domain: List[List[float]]
    dim: int
    n_params: int
    sympy_integrand: Any = None
    sympy_integral: Any = None
    variables: Optional[List[Symbol]] = None
    cov_metadata: Optional[List[Dict[str, Any]]] = None
    last_result: Optional[IntegrationResult] = None

    # ------------------------------------------------------------------
    # Quadrature rule lookup
    # ------------------------------------------------------------------
    @staticmethod
    def _rule_simpson(a: float, b: float, N: int, *, device=None, dtype=None):
        """Composite Simpson nodes and weights on ``[a, b]`` (odd ``N >= 3``)."""
        return _cached_rule("simpson", float(a), float(b), int(N), device, dtype)

    @staticmethod
    def _rule_trapezoid(a: float, b: float, N: int, *, device=None, dtype=None):
        """Composite trapezoid nodes and weights on ``[a, b]`` (``N >= 2``)."""
        return _cached_rule("trapezoid", float(a), float(b), int(N), device, dtype)

    @staticmethod
    def _rule_gauss_legendre(a: float, b: float, N: int, *, device=None, dtype=None):
        """Gauss–Legendre nodes and weights mapped to ``[a, b]``."""
        return _cached_rule("gauss-legendre", float(a), float(b), int(N), device, dtype)

    @staticmethod
    def _rule_gauss_kronrod(a: float, b: float, N: int, *, device=None, dtype=None):
        """Kronrod nodes and weights mapped to ``[a, b]`` (odd ``N >= 3``)."""
        return _cached_rule("gauss-kronrod", float(a), float(b), int(N), device, dtype)

    @staticmethod
    def _resolve_quadrature_rule(method: Union[str, QuadratureRule, None]) -> QuadratureRule:
        """Resolve a rule name or custom callable to ``(a, b, N, *, device, dtype) -> (x, w)``.

        Examples
        --------
        >>> rule = TorchExpr._resolve_quadrature_rule("gauss-legendre")
        >>> pts, w = rule(0.0, 1.0, 5, device=torch.device("cpu"), dtype=torch.float64)
        >>> round(float((w * pts**2).sum()), 12)
        0.333333333333
        """
        if callable(method):
            return method

        method_name = "simpson" if method is None else str(method).strip().lower()
        rule_name = _RULE_ALIASES.get(method_name)
        if rule_name is None:
            raise ValueError(
                "Unknown integration method. Expected one of "
                "{'simpson', 'trapezoid', 'gauss-legendre', 'gauss-kronrod'} "
                f"or a callable. Got: {method}"
            )

        def rule(a, b, N, *, device=None, dtype=None):
            return _cached_rule(rule_name, float(a), float(b), int(N), device, dtype)

        return rule

    # ------------------------------------------------------------------
    # Input & tensor-shape normalisation
    # ------------------------------------------------------------------
    @staticmethod
    def _is_scalar_like(x: Any) -> bool:
        """Return ``True`` for Python, NumPy, PyTorch, SymPy, or mpmath scalars."""
        if torch.is_tensor(x):
            return x.ndim == 0
        if isinstance(x, (int, float, complex, np.number)):
            return True
        if isinstance(x, np.ndarray):
            return x.ndim == 0
        for cast in (float, complex):
            try:
                cast(x)
                return True
            except (TypeError, ValueError):
                continue
        return False

    @staticmethod
    def _to_tensor(value: Any, *, device=None, dtype=None) -> torch.Tensor:
        """Convert scalars, NumPy arrays, or SymPy/mpmath values into a PyTorch tensor."""
        if torch.is_tensor(value):
            return (
                value.to(device=device, dtype=dtype)
                if dtype is not None
                else value.to(device=device)
            )

        try:
            return torch.as_tensor(value, device=device, dtype=dtype)
        except (TypeError, RuntimeError, ValueError):
            pass

        array = value if isinstance(value, np.ndarray) else None
        if array is None:
            try:
                array = np.asarray(value)
            except (TypeError, ValueError):
                array = None

        if isinstance(array, np.ndarray) and array.ndim > 0:
            if array.dtype == object:
                try:
                    array = array.astype(np.float64)
                except (TypeError, ValueError):
                    array = np.vectorize(complex, otypes=[np.complex128])(array)
            return torch.as_tensor(array, device=device)

        try:
            return torch.as_tensor(complex(value), device=device)
        except (TypeError, ValueError):
            return torch.as_tensor(float(value), device=device, dtype=dtype)

    @staticmethod
    def _normalize_params_values(
        params_values: Any, n_params: int, *, device, dtype
    ) -> Tuple[torch.Tensor, Tuple[int, ...]]:
        """Normalise ``params_values`` into ``(params_flat, batch_shape)``.

        ``params_flat`` has shape ``(batch_size, n_params)``.

        Examples
        --------
        >>> grid = torch.ones((3, 4, 2), dtype=torch.float64)
        >>> flat, shape = TorchExpr._normalize_params_values(
        ...     grid, 2, device=torch.device("cpu"), dtype=torch.float64
        ... )
        >>> tuple(flat.shape), shape
        ((12, 2), (3, 4))
        """
        if params_values is None:
            if n_params != 0:
                raise ValueError(f"Expected {n_params} params; got None")
            return torch.empty((1, 0), device=device, dtype=dtype), ()

        if torch.is_tensor(params_values) or isinstance(params_values, np.ndarray):
            params_tensor = TorchExpr._to_tensor(params_values, device=device)
            if params_tensor.ndim == 0 or params_tensor.shape[-1] != n_params:
                raise ValueError(
                    f"params_values last dimension must be n_params={n_params}; "
                    f"got shape={tuple(params_tensor.shape)}"
                )
            batch_shape = tuple(params_tensor.shape[:-1])
            batch_size = math.prod(batch_shape) if batch_shape else 1
            params_flat = params_tensor.reshape(batch_size, n_params).to(
                device=device, dtype=dtype
            )
            return params_flat, batch_shape

        if not isinstance(params_values, (list, tuple)):
            params_values = [params_values]
        if len(params_values) != n_params:
            raise ValueError(f"Expected {n_params} params; got {len(params_values)}")

        tensors = [TorchExpr._to_tensor(v, device=device) for v in params_values]
        batch_shape = next((tuple(t.shape) for t in tensors if t.ndim > 0), ())

        aligned = []
        for tensor in tensors:
            if tensor.ndim == 0:
                aligned.append(tensor.expand(batch_shape) if batch_shape else tensor)
            elif tuple(tensor.shape) != batch_shape:
                raise ValueError(
                    "All parameter tensors must have the same shape; got "
                    f"{tuple(tensor.shape)} vs {batch_shape}"
                )
            else:
                aligned.append(tensor)

        params_tensor = (
            torch.stack(aligned, dim=-1)
            if aligned
            else torch.empty(batch_shape + (0,), device=device, dtype=dtype)
        )
        if dtype is not None:
            params_tensor = params_tensor.to(dtype=dtype)
        batch_size = math.prod(batch_shape) if batch_shape else 1
        return params_tensor.reshape(batch_size, n_params), batch_shape

    @staticmethod
    def _align_values(
        values: Any, n_points: int, n_batch: int, *, device
    ) -> torch.Tensor:
        """Broadcast or reshape an integrand evaluation to ``(n_points, n_batch)``."""
        if not torch.is_tensor(values):
            values = TorchExpr._to_tensor(values, device=device)
        elif values.device != device:
            values = values.to(device=device)

        target = (n_points, n_batch)
        if values.ndim == 0:
            values = values.reshape(1, 1)
        elif values.ndim == 1:
            if values.shape[0] == n_points:
                values = values.unsqueeze(1)
            elif values.shape[0] == n_batch:
                values = values.unsqueeze(0)
            elif values.shape[0] == 1:
                values = values.reshape(1, 1)
            else:
                raise RuntimeError(
                    f"Unexpected integrand output shape {tuple(values.shape)}; expected {target}"
                )
        elif values.ndim == 2:
            rows, cols = values.shape
            if not (rows in (n_points, 1) and cols in (n_batch, 1)) and (rows, cols) == (
                n_batch,
                n_points,
            ):
                values = values.t()
        else:
            raise RuntimeError(
                f"Unexpected integrand output shape {tuple(values.shape)}; expected {target}"
            )

        if tuple(values.shape) != target:
            try:
                values = values.expand(target).contiguous()
            except RuntimeError as exc:
                raise RuntimeError(
                    f"Unexpected integrand output shape {tuple(values.shape)}; expected {target}"
                ) from exc
        return values

    @staticmethod
    def _make_grid_chunker(
        coords_1d: Sequence[torch.Tensor],
        weights_1d: Sequence[torch.Tensor],
        *,
        materialize_limit: int = 1 << 23,
    ) -> Tuple[int, Callable[[int, int], Tuple[torch.Tensor, torch.Tensor]]]:
        """Return ``(n_points, take_slice)`` for a tensor-product quadrature grid.

        Materialises small grids once and computes large grids lazily via stride arithmetic.
        """
        dim = len(coords_1d)
        sizes = [int(c.numel()) for c in coords_1d]
        n_points = math.prod(sizes)
        device = coords_1d[0].device

        if n_points * dim <= materialize_limit:
            if dim == 1:
                grid = coords_1d[0].unsqueeze(1)
                weights = weights_1d[0]
            else:
                grid = torch.cartesian_prod(*coords_1d)
                weights = weights_1d[0]
                for w_1d in weights_1d[1:]:
                    weights = torch.kron(weights, w_1d)

            def take_materialized(start: int, stop: int):
                return grid[start:stop], weights[start:stop]

            return n_points, take_materialized

        strides = [1] * dim
        for axis in range(dim - 2, -1, -1):
            strides[axis] = strides[axis + 1] * sizes[axis + 1]

        def take_lazy(start: int, stop: int):
            flat_idx = torch.arange(start, stop, device=device)
            columns = []
            weights = None
            for axis in range(dim):
                idx = torch.div(flat_idx, strides[axis], rounding_mode="floor") % sizes[axis]
                columns.append(coords_1d[axis][idx])
                w_axis = weights_1d[axis][idx]
                weights = w_axis if weights is None else weights * w_axis
            return torch.stack(columns, dim=1), weights

        return n_points, take_lazy

    @staticmethod
    def _cached_grid_chunker(key, coords_1d, weights_1d):
        """LRU-cached wrapper around :meth:`_make_grid_chunker` for materialised grids."""
        cached = _GRID_CACHE.get(key)
        if cached is not None:
            _GRID_CACHE.move_to_end(key)
            return cached

        n_points, take = TorchExpr._make_grid_chunker(coords_1d, weights_1d)
        if n_points * len(coords_1d) <= _GRID_CACHE_MAX_ELEMENTS:
            _GRID_CACHE[key] = (n_points, take)
            while len(_GRID_CACHE) > _GRID_CACHE_MAXSIZE:
                _GRID_CACHE.popitem(last=False)
        return n_points, take

    # ------------------------------------------------------------------
    # `torchquad` integration backends
    # ------------------------------------------------------------------
    def torchquad_integrate(
        self, params_values=None, method=None, N: int = 21, device=None, dtype=None
    ):
        """Integrate for a single parameter point using ``torchquad`` (default: ``Simpson``).

        Examples
        --------
        >>> import sympy as sp, torch
        >>> from torchquad import GaussLegendre
        >>> from torchsympy import TorchSymPy
        >>> x, k = sp.symbols("x k", real=True)
        >>> texpr = TorchSymPy().torchify(sp.Integral(x**2 + k, (x, 0, 1)))
        >>> re, im = texpr.torchquad_integrate(
        ...     params_values=[2.0], method=GaussLegendre(), N=11, dtype=torch.float64
        ... )
        >>> round(float(re), 6), float(im)  # 1/3 + 2 = 2.333333
        (2.333333, 0.0)
        """
        from torchquad import Simpson

        if method is None:
            method = Simpson()

        if params_values is None:
            param_list: List[Any] = []
        elif torch.is_tensor(params_values) or isinstance(params_values, np.ndarray):
            param_list = (
                list(params_values.reshape(-1)) if params_values.ndim else [params_values]
            )
        elif isinstance(params_values, (list, tuple)):
            param_list = list(params_values)
        else:
            param_list = [params_values]

        if len(param_list) != self.n_params:
            raise ValueError(f"Expected {self.n_params} params; got {len(param_list)}")

        converted_by_device: Dict[torch.device, List[torch.Tensor]] = {}

        def params_on(dev: torch.device) -> List[torch.Tensor]:
            cached = converted_by_device.get(dev)
            if cached is None:
                cached = [self._to_tensor(v, device=dev, dtype=dtype) for v in param_list]
                converted_by_device[dev] = cached
            return cached

        def integrand(domain_points: torch.Tensor) -> torch.Tensor:
            points = domain_points.to(dtype=dtype) if dtype is not None else domain_points
            cols = (points[:, i] for i in range(points.shape[1]))
            raw = self.func(*cols, *params_on(points.device))
            out = raw if torch.is_tensor(raw) else torch.as_tensor(raw, device=points.device)
            if dtype is not None and out.is_floating_point():
                out = out.to(dtype=dtype)
            return out

        domain_tensor = torch.tensor(
            self.domain,
            dtype=dtype if dtype is not None else torch.float64,
            device=device,
        )
        with _temporary_default_device(device):
            result = method.integrate(
                integrand,
                dim=self.dim,
                N=N ** max(self.dim, 1),
                integration_domain=domain_tensor,
            )
        return _split_real_imag(result)

    def torchquad_integrate_vectorized(
        self,
        params_values=None,
        method=None,
        N: int = 21,
        chunk_size_params: Union[int, str, None] = None,
        device=None,
        dtype=None,
    ):
        """Vectorized ``torchquad`` integration passing raw parameter tensors to ``self.func``.

        Examples
        --------
        >>> import sympy as sp, torch
        >>> from torchquad import GaussLegendre
        >>> from torchsympy import TorchSymPy
        >>> x, a = sp.symbols("x a", real=True)
        >>> texpr = TorchSymPy().torchify(sp.Integral(a * x**2, (x, 0, 1)))
        >>> a_batch = torch.tensor([3.0, 6.0, 9.0], dtype=torch.float64)
        >>> re, _ = texpr.torchquad_integrate_vectorized(
        ...     params_values=[a_batch],
        ...     method=GaussLegendre(),
        ...     N=11,
        ...     chunk_size_params="auto",
        ...     dtype=torch.float64,
        ... )
        >>> [round(v, 6) for v in re.tolist()]
        [1.0, 2.0, 3.0]
        """
        if method is None:
            from torchquad import Simpson

            method = Simpson()

        params = list(params_values) if params_values is not None else []
        inferred_device = (
            device
            if device is not None
            else next((p.device for p in params if torch.is_tensor(p)), None)
        )
        inferred_dtype = (
            dtype
            if dtype is not None
            else next(
                (p.dtype for p in params if torch.is_tensor(p) and p.is_floating_point()),
                torch.float64,
            )
        )
        resolved_chunk = self._resolve_chunk_size_params(
            chunk_size_params, params, N, inferred_device, inferred_dtype
        )
        domain_tensor = torch.tensor(
            self.domain, dtype=inferred_dtype, device=inferred_device
        )

        def integrate_with(local_params: Sequence[Any]):
            def integrand(domain_points: torch.Tensor):
                dev = domain_points.device
                tensors = [self._to_tensor(p, device=dev) for p in local_params]
                max_param_ndim = max((p.ndim for p in tensors), default=0)
                lead_shape = [-1] + [1] * max_param_ndim
                var_args = [
                    domain_points[:, i].view(*lead_shape) for i in range(self.dim)
                ]
                return self.func(*var_args, *tensors)

            with _temporary_default_device(inferred_device):
                return method.integrate(
                    integrand,
                    dim=self.dim,
                    N=N ** max(self.dim, 1),
                    integration_domain=domain_tensor,
                )

        if resolved_chunk is None:
            try:
                result = integrate_with(params)
            except (RuntimeError, MemoryError) as exc:
                if not _is_out_of_memory_error(exc):
                    raise
                _release_memory(inferred_device)
                recovery = self._recovery_chunk_size_params(
                    params, N, inferred_device, inferred_dtype
                )
                logger.warning(
                    "vectorized quadrature ran out of memory with the whole parameter "
                    "mesh in one call; retrying in chunks of {} values",
                    recovery,
                )
                result = self._integrate_in_param_chunks(params, integrate_with, recovery)
        else:
            result = self._integrate_in_param_chunks(params, integrate_with, resolved_chunk)

        if torch.is_tensor(result) and result.ndim > 0 and result.shape[-1] == 1:
            result = result.squeeze(-1)
        return _split_real_imag(result)

    @staticmethod
    def _is_auto_chunk_size(chunk_size_params: Any) -> bool:
        """Return ``True`` when ``chunk_size_params`` is ``"auto"`` (case-insensitive)."""
        return (
            isinstance(chunk_size_params, str)
            and chunk_size_params.strip().lower() == "auto"
        )

    def _resolve_chunk_size_params(
        self,
        chunk_size_params: Any,
        params: Sequence[Any],
        N: int,
        device=None,
        dtype=None,
    ) -> Optional[int]:
        """Validate and resolve ``chunk_size_params`` to a positive int or ``None``."""
        if chunk_size_params is None:
            return None
        if self._is_auto_chunk_size(chunk_size_params):
            return self._auto_chunk_size_params(params, N, device, dtype)
        if isinstance(chunk_size_params, bool) or not isinstance(
            chunk_size_params, (int, np.integer)
        ):
            raise ValueError(
                "chunk_size_params must be a positive integer, 'auto' or None; "
                f"got {chunk_size_params!r}"
            )
        if chunk_size_params <= 0:
            raise ValueError(
                f"chunk_size_params must be positive; got {chunk_size_params}"
            )
        return int(chunk_size_params)

    def _recovery_chunk_size_params(
        self, params: Sequence[Any], N: int, device=None, dtype=None
    ) -> int:
        """Compute a smaller fallback chunk size after an unchunked OOM failure."""
        batch_sizes = [
            int(np.prod(np.shape(p)))
            for p in params
            if not self._is_scalar_like(p) and np.ndim(p) > 0
        ]
        batch_size = max(batch_sizes) if batch_sizes else 1
        points = max(1, N ** max(self.dim, 1))
        budget = max(1, elements_budget(device, dtype) // points)
        return max(1, min(budget, max(1, batch_size // 2)))

    def _auto_chunk_size_params(
        self, params: Sequence[Any], N: int, device=None, dtype=None
    ) -> Optional[int]:
        """Pick an automatic parameter chunk size when total elements exceed device budget."""
        batch_sizes = [
            int(np.prod(np.shape(p)))
            for p in params
            if not self._is_scalar_like(p) and np.ndim(p) > 0
        ]
        if not batch_sizes:
            return None
        batch_size = max(batch_sizes)

        points = max(1, N ** max(self.dim, 1))
        budget = elements_budget(device, dtype)
        if points * batch_size <= budget:
            return None

        chunk = max(1, budget // points)
        logger.debug(
            "vectorized quadrature: {} parameter values x ~{} quadrature points "
            "exceeds the {} element budget; chunking into groups of {}",
            batch_size,
            points,
            budget,
            chunk,
        )
        return chunk

    def _integrate_in_param_chunks(
        self,
        params: Sequence[Any],
        integrate_with: Callable[[Sequence[Any]], Any],
        chunk_size_params: int,
    ) -> torch.Tensor:
        """Evaluate ``integrate_with`` over flattened parameter slices and reshape back."""
        tensors = [self._to_tensor(p) for p in params]
        batch_shapes = {tuple(t.shape) for t in tensors if t.ndim > 0}
        if not batch_shapes:
            return integrate_with(tensors)
        if len(batch_shapes) > 1:
            raise ValueError(
                "chunk_size_params requires all non-scalar parameters to have the "
                f"same shape; got {sorted(batch_shapes)}"
            )

        batch_shape = batch_shapes.pop()
        batch_size = math.prod(batch_shape)
        flat = [t.reshape(-1) if t.ndim > 0 else t for t in tensors]

        def evaluate(start: int, stop: int) -> torch.Tensor:
            chunk_params = [t[start:stop] if t.ndim > 0 else t for t in flat]
            piece = integrate_with(chunk_params)
            piece = piece if torch.is_tensor(piece) else self._to_tensor(piece)
            return piece.reshape(-1)

        pieces = _chunked_with_oom_retry(
            batch_size,
            chunk_size_params,
            evaluate,
            label="vectorized quadrature",
            device=next((t.device for t in tensors if torch.is_tensor(t)), None),
        )
        return torch.cat(pieces).reshape(batch_shape)

    # ------------------------------------------------------------------
    # Batched fixed-grid tensor-product quadrature
    # ------------------------------------------------------------------
    def torch_integrate_batched(
        self,
        *,
        params_values=None,
        method: Union[str, QuadratureRule] = "simpson",
        N: int = 121,
        chunk_size_params: int = 256,
        chunk_size_points: Optional[int] = None,
        device=None,
        dtype=None,
        return_info: bool = False,
    ):
        """Batched tensor-product quadrature across arbitrary parameter shapes.

        Parameters
        ----------
        params_values : tensor | sequence | None
            Parameter batch of shape ``(..., n_params)`` or sequence of ``n_params`` tensors.
        method : {"simpson", "trapezoid", "gauss-legendre", "gauss-kronrod"} or callable
            1D quadrature rule mapped across each axis of ``self.domain``.
        N : int
            Nodes per axis (odd for Simpson and Gauss–Kronrod).
        chunk_size_params, chunk_size_points : int, optional
            Batch and grid slice sizes controlling peak memory consumption.
        return_info : bool, optional
            Return an :class:`IntegrationResult` when ``True``, else ``(real, imag)``.

        Examples
        --------
        Batched Gauss–Legendre parameter sweep with reverse-mode ``autograd``:

        >>> import sympy as sp, torch
        >>> from torchsympy import TorchSymPy
        >>> x, k = sp.symbols("x k", real=True)
        >>> texpr = TorchSymPy().torchify(
        ...     sp.Integral(sp.exp(-x**2) * sp.cos(k * x), (x, -sp.oo, sp.oo))
        ... )
        >>> k_vals = torch.tensor([[1.0], [2.0]], dtype=torch.float64, requires_grad=True)
        >>> re, _ = texpr.torch_integrate_batched(
        ...     params_values=k_vals, method="gauss-legendre", N=121, dtype=torch.float64
        ... )
        >>> (grad_k,) = torch.autograd.grad(re.sum(), k_vals)
        >>> [round(v, 5) for v in grad_k.squeeze(-1).tolist()]
        [-0.69019, -0.65205]
        """
        if self.dim <= 0:
            raise ValueError(f"self.dim must be positive; got dim={self.dim}")
        if self.n_params < 0:
            raise ValueError(
                f"self.n_params must be non-negative; got n_params={self.n_params}"
            )
        if len(self.domain) != self.dim:
            raise ValueError(
                f"self.domain must have length dim={self.dim}; got {len(self.domain)}"
            )
        if chunk_size_params <= 0:
            raise ValueError(
                f"chunk_size_params must be positive; got {chunk_size_params}"
            )
        if chunk_size_points is not None and chunk_size_points <= 0:
            raise ValueError(
                f"chunk_size_points must be positive; got {chunk_size_points}"
            )

        device, compute_dtype, param_dtype = _resolve_device_dtype(device, dtype)
        complex_dtype = _complex_dtype(compute_dtype)

        params_flat, batch_shape = self._normalize_params_values(
            params_values, self.n_params, device=device, dtype=param_dtype
        )
        batch_size = int(params_flat.shape[0])

        rule = self._resolve_quadrature_rule(method)
        rule_key = method if callable(method) else str(method).strip().lower()

        coords_1d: List[torch.Tensor] = []
        weights_1d: List[torch.Tensor] = []
        for bounds in self.domain:
            coords, weights = rule(
                float(bounds[0]), float(bounds[1]), N, device=device, dtype=compute_dtype
            )
            coords = torch.as_tensor(coords, device=device, dtype=compute_dtype).reshape(-1)
            weights = torch.as_tensor(weights, device=device, dtype=compute_dtype).reshape(-1)
            if coords.numel() != weights.numel():
                raise ValueError(
                    "Quadrature rule returned mismatched coordinates/weights lengths: "
                    f"{coords.numel()} vs {weights.numel()}"
                )
            coords_1d.append(coords)
            weights_1d.append(weights)

        grid_key = (
            rule_key,
            tuple((float(b[0]), float(b[1])) for b in self.domain),
            int(N),
            device,
            compute_dtype,
        )
        n_points, take_grid = self._cached_grid_chunker(grid_key, coords_1d, weights_1d)
        points_per_chunk = n_points if chunk_size_points is None else chunk_size_points

        re_out = torch.empty(batch_size, device=device, dtype=compute_dtype)
        im_out = torch.zeros(batch_size, device=device, dtype=compute_dtype)

        for start_param in range(0, batch_size, chunk_size_params):
            stop_param = min(batch_size, start_param + chunk_size_params)
            n_batch = stop_param - start_param
            param_chunk = params_flat[start_param:stop_param, :]
            param_args = [
                param_chunk[:, idx].unsqueeze(0) for idx in range(self.n_params)
            ]

            re_acc = torch.zeros(n_batch, device=device, dtype=compute_dtype)
            im_acc = torch.zeros(n_batch, device=device, dtype=compute_dtype)
            saw_complex = False

            for start_pt in range(0, n_points, points_per_chunk):
                stop_pt = min(n_points, start_pt + points_per_chunk)
                grid_chunk, weight_chunk = take_grid(start_pt, stop_pt)
                n_pts = stop_pt - start_pt

                var_args = [grid_chunk[:, d].unsqueeze(1) for d in range(self.dim)]
                values = self._align_values(
                    self.func(*var_args, *param_args), n_pts, n_batch, device=device
                )

                if torch.is_complex(values):
                    saw_complex = True
                    contrib = weight_chunk.to(complex_dtype) @ values.to(complex_dtype)
                    re_acc += contrib.real
                    im_acc += contrib.imag
                else:
                    re_acc += weight_chunk @ values.to(compute_dtype)

            re_out[start_param:stop_param] = re_acc
            if saw_complex:
                im_out[start_param:stop_param] = im_acc

        re_res = re_out.reshape(batch_shape)
        im_res = im_out.reshape(batch_shape)
        if not return_info:
            return re_res, im_res

        trunc_err, _ = self.estimate_truncation_error(
            params_values=params_values, device=device, dtype=compute_dtype
        )
        quad_err = torch.full_like(re_res, float("nan"))
        info = IntegrationResult(
            real=re_res,
            imag=im_res,
            error_estimate=trunc_err if trunc_err is not None else quad_err,
            quadrature_error=quad_err,
            truncation_error=trunc_err,
            converged=True,
            status="fixed_grid",
            n_nodes=int(N),
            n_evaluations=int(n_points * batch_size),
            strategy="batched",
            details={"method": rule_key},
        )
        self.last_result = info
        return info

    # ------------------------------------------------------------------
    # Endpoint truncation error diagnostics (for infinite-domain maps)
    # ------------------------------------------------------------------
    def _estimate_de_axis_truncation(
        self,
        axis_idx: int,
        lower_inf: bool,
        upper_inf: bool,
        eval_along_axis: Callable[[int, torch.Tensor], torch.Tensor],
        cross_volume: float,
        total_trunc: torch.Tensor,
        *,
        device: torch.device,
        compute_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, bool]:
        """Estimate boundary tail error for a Takahasi–Mori double-exponential axis."""
        non_decaying = False
        a_dom, b_dom = float(self.domain[axis_idx][0]), float(self.domain[axis_idx][1])
        step_h = min(0.25, 0.1 * (b_dom - a_dom))

        for is_active, boundary, direction in (
            (lower_inf, a_dom, 1.0),
            (upper_inf, b_dom, -1.0),
        ):
            if not is_active:
                continue
            probes = torch.tensor(
                [
                    boundary,
                    boundary + direction * 0.37 * step_h,
                    boundary + direction * step_h,
                    boundary + direction * 2.0 * step_h,
                ],
                device=device,
                dtype=compute_dtype,
            )
            vals = eval_along_axis(axis_idx, probes)
            mags = torch.abs(vals).to(compute_dtype)
            g0, g_mid, g1 = mags[0], mags[1], mags[2]

            finite_mask = torch.isfinite(g0) & (g0 > 1e-290)
            if not bool(torch.any(finite_mask)):
                if bool(torch.any(~torch.isfinite(g0))):
                    non_decaying = True
                    total_trunc = torch.where(
                        ~torch.isfinite(g0),
                        torch.full_like(total_trunc, float("inf")),
                        total_trunc,
                    )
                continue

            ratio = torch.clamp(g1, min=1e-300) / torch.clamp(g0, min=1e-300)
            kappa = torch.log(ratio) / step_h
            real_part = vals.real if torch.is_complex(vals) else vals
            sign_flip = (real_part[0] * real_part[1] < 0) | (
                real_part[1] * real_part[2] < 0
            )
            bad = finite_mask & ((kappa <= 0.1) | sign_flip)
            if bool(torch.any(bad & (g0 * step_h > 1e-14))):
                non_decaying = True

            est = torch.where(
                finite_mask,
                torch.where(
                    kappa > 0.1,
                    g0 / kappa,
                    torch.maximum(g0, g_mid) * max(1.0, step_h),
                ),
                torch.zeros_like(g0),
            )
            total_trunc = total_trunc + cross_volume * est

        return total_trunc, non_decaying

    def _estimate_open_axis_truncation(
        self,
        axis_idx: int,
        meta: Dict[str, Any],
        lower_inf: bool,
        upper_inf: bool,
        eval_along_axis: Callable[[int, torch.Tensor], torch.Tensor],
        cross_volume: float,
        total_trunc: torch.Tensor,
        *,
        device: torch.device,
        compute_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, bool]:
        """Estimate omitted tail error via local power-law fitting near open singular endpoints."""
        eps_val = float(meta.get("inset_eps", 0.0))
        if eps_val <= 0.0:
            return total_trunc, False

        non_decaying = False
        open_low, open_high = meta["open_interval"]
        width = float(open_high) - float(open_low)

        for is_active, sing_pt, direction in (
            (lower_inf, float(open_low), 1.0),
            (upper_inf, float(open_high), -1.0),
        ):
            if not is_active:
                continue
            s1 = eps_val
            s2 = min(2.0 * eps_val, 0.2 * width)
            s3 = min(4.0 * eps_val, 0.35 * width)
            sa = min(1.27201965 * eps_val, 0.15 * width)
            sb = min(1.61803399 * eps_val, 0.18 * width)
            probes = torch.tensor(
                [
                    sing_pt + direction * s1,
                    sing_pt + direction * sa,
                    sing_pt + direction * sb,
                    sing_pt + direction * s2,
                    sing_pt + direction * s3,
                ],
                device=device,
                dtype=compute_dtype,
            )
            vals = eval_along_axis(axis_idx, probes)
            mags = torch.abs(vals).to(compute_dtype)
            g1, ga, gb, g2, g3 = mags[0], mags[1], mags[2], mags[3], mags[4]

            active = torch.isfinite(g1) & (g1 > 1e-290)
            if bool(torch.any(~torch.isfinite(g1))):
                non_decaying = True
                total_trunc = torch.where(
                    ~torch.isfinite(g1),
                    torch.full_like(total_trunc, float("inf")),
                    total_trunc,
                )
            if not bool(torch.any(active)):
                continue

            denom12 = max(1e-12, math.log(max(s2 / s1, 1.000001)))
            denom23 = max(1e-12, math.log(max(s3 / s2, 1.000001)))
            gamma12 = (
                1.0
                + torch.log(torch.clamp(g2, min=1e-300) / torch.clamp(g1, min=1e-300))
                / denom12
            )
            gamma23 = (
                1.0
                + torch.log(torch.clamp(g3, min=1e-300) / torch.clamp(g2, min=1e-300))
                / denom23
            )
            gamma = torch.minimum(gamma12, gamma23)

            real_part = vals.real if torch.is_complex(vals) else vals
            osc = (
                (real_part[0] * real_part[1] < 0)
                | (real_part[1] * real_part[2] < 0)
                | (real_part[2] * real_part[3] < 0)
            )
            if torch.is_complex(vals):
                im_part = vals.imag
                osc = (
                    osc
                    | (im_part[0] * im_part[1] < 0)
                    | (im_part[1] * im_part[2] < 0)
                )

            peak_g = torch.maximum(torch.maximum(g1, ga), torch.maximum(gb, g2))
            slow = active & ((gamma <= 0.05) | osc)
            if bool(torch.any(slow & (eps_val * peak_g > 1e-14))):
                non_decaying = True

            est_smooth = (eps_val * g1) / torch.clamp(gamma, min=0.05)
            est_bad = eps_val * peak_g / 0.05
            est = torch.where(
                active,
                torch.where(slow, est_bad, est_smooth),
                torch.zeros_like(g1),
            )
            total_trunc = total_trunc + cross_volume * est

        return total_trunc, non_decaying

    def estimate_truncation_error(
        self,
        params_values=None,
        *,
        device=None,
        dtype=None,
    ) -> Tuple[Optional[torch.Tensor], bool]:
        """Estimate omitted infinite-endpoint tail error separately from quadrature error.

        Examples
        --------
        Compare omitted endpoint tail error on the Cauchy integral ``int_{-oo}^{oo} dx/(1+x^2)``
        under ``tangent`` (``2 * cov_eps = 2e-7``) vs. ``double-exponential`` (``< 1e-20``):

        >>> import sympy as sp
        >>> from torchsympy import TorchSymPy
        >>> x = sp.Symbol("x", real=True)
        >>> lt = TorchSymPy()
        >>> cauchy = sp.Integral(1 / (1 + x**2), (x, -sp.oo, sp.oo))
        >>> t_tan = lt.torchify(cauchy, change_of_variables_method="tangent", cov_eps=1e-7)
        >>> err_tan, bad_tan = t_tan.estimate_truncation_error()
        >>> round(float(err_tan), 10), bad_tan
        (2e-07, False)
        >>> t_de = lt.torchify(cauchy, change_of_variables_method="double-exponential")
        >>> err_de, _ = t_de.estimate_truncation_error()
        >>> float(err_de) < 1e-20
        True
        """
        if not self.cov_metadata or not any(
            meta.get("is_infinite", False) for meta in self.cov_metadata
        ):
            return None, False

        device, compute_dtype, param_dtype = _resolve_refined_device_dtype(device, dtype)
        params_flat, batch_shape = self._normalize_params_values(
            params_values, self.n_params, device=device, dtype=param_dtype
        )
        batch_size = int(params_flat.shape[0])
        total_trunc = torch.zeros(batch_size, device=device, dtype=compute_dtype)
        non_decaying = False

        midpoints = [0.5 * (float(b[0]) + float(b[1])) for b in self.domain]
        axis_widths = [max(1e-30, float(b[1]) - float(b[0])) for b in self.domain]

        with torch.no_grad():
            param_args = [
                params_flat[:, idx].unsqueeze(0) for idx in range(self.n_params)
            ]

            def eval_along_axis(axis_idx: int, t_pts: torch.Tensor) -> torch.Tensor:
                n_pts = int(t_pts.numel())
                var_args = [
                    t_pts.reshape(n_pts, 1)
                    if d_idx == axis_idx
                    else torch.full(
                        (n_pts, 1), midpoints[d_idx], device=device, dtype=compute_dtype
                    )
                    for d_idx in range(self.dim)
                ]
                return self._align_values(
                    self.func(*var_args, *param_args), n_pts, batch_size, device=device
                )

            for axis_idx, meta in enumerate(self.cov_metadata):
                if not meta.get("is_infinite", False):
                    continue
                lower_inf = bool(meta.get("lower_is_inf", False))
                upper_inf = bool(meta.get("upper_is_inf", False))
                cross_volume = math.prod(
                    axis_widths[d] for d in range(self.dim) if d != axis_idx
                )

                if meta.get("method", "tangent") == "double-exponential":
                    total_trunc, axis_bad = self._estimate_de_axis_truncation(
                        axis_idx,
                        lower_inf,
                        upper_inf,
                        eval_along_axis,
                        cross_volume,
                        total_trunc,
                        device=device,
                        compute_dtype=compute_dtype,
                    )
                else:
                    total_trunc, axis_bad = self._estimate_open_axis_truncation(
                        axis_idx,
                        meta,
                        lower_inf,
                        upper_inf,
                        eval_along_axis,
                        cross_volume,
                        total_trunc,
                        device=device,
                        compute_dtype=compute_dtype,
                    )
                non_decaying = non_decaying or axis_bad

        return total_trunc.reshape(batch_shape), non_decaying

    # ------------------------------------------------------------------
    # Adaptive Gauss–Kronrod quadrature (1D, 2D, and 3D)
    # ------------------------------------------------------------------
    def _integrate_adaptive_1d(
        self,
        params_flat: torch.Tensor,
        *,
        rtol_eff: float,
        atol_eff: float,
        n_gauss: int,
        start_panels: int,
        max_panels: int,
        chunk_p: int,
        device: torch.device,
        compute_dtype: torch.dtype,
        complex_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, torch.Tensor, bool, str, int, int, int]:
        """1D adaptive composite $(G_n, K_{2n+1})$ panel refinement with anti-aliasing probes."""
        batch_size = int(params_flat.shape[0])
        a_dom, b_dom = float(self.domain[0][0]), float(self.domain[0][1])
        eps_mach = float(torch.finfo(compute_dtype).eps)
        n_evals = 0

        # Pre-estimate initial panel count via Golden-ratio sign-change probe
        n_probe = 64
        probe_pts = _golden_quasi_uniform_points(
            a_dom, b_dom, n_probe, device=device, dtype=compute_dtype
        )
        sample_b = min(batch_size, 16)
        sample_idx = torch.linspace(0, batch_size - 1, sample_b, device=device).long()
        sample_params = [
            params_flat[sample_idx, i].unsqueeze(0) for i in range(self.n_params)
        ]

        with torch.no_grad():
            probe_vals = self._align_values(
                self.func(probe_pts.unsqueeze(1), *sample_params),
                n_probe,
                sample_b,
                device=device,
            )
            n_evals += n_probe * sample_b
            flips = _count_sign_flips(probe_vals, include_imag=True)

        n_panels = max(1, int(start_panels), flips)
        n_panels = 1 << max(0, int(math.ceil(math.log2(max(1, n_panels)))))
        n_panels = min(n_panels, max(1, int(max_panels)))

        n_gk = 2 * int(n_gauss) + 1
        prev_val: Optional[torch.Tensor] = None
        prev_rel: Optional[float] = None
        stalled = 0
        status = "converged"
        converged = True

        while True:
            boundaries = torch.linspace(
                a_dom, b_dom, n_panels + 1, device=device, dtype=compute_dtype
            )
            p_nodes, p_wk, p_wg = _panel_gk_nodes_weights(boundaries, n_gauss)
            n_pts_total = int(p_nodes.numel())
            pts_budget = max(
                n_gk,
                (elements_budget(device, compute_dtype) // max(1, chunk_p)) // n_gk * n_gk,
            )
            panels_per_step = max(1, pts_budget // n_gk)

            val_chunks: List[torch.Tensor] = []
            err_chunks: List[torch.Tensor] = []
            for start_b in range(0, batch_size, chunk_p):
                stop_b = min(batch_size, start_b + chunk_p)
                nb = stop_b - start_b
                p_args = [
                    params_flat[start_b:stop_b, i].unsqueeze(0)
                    for i in range(self.n_params)
                ]
                ik_acc = torch.zeros(nb, device=device, dtype=complex_dtype)
                err_acc = torch.zeros(nb, device=device, dtype=compute_dtype)

                for p_start in range(0, n_panels, panels_per_step):
                    p_stop = min(n_panels, p_start + panels_per_step)
                    np_sub = p_stop - p_start
                    sub_nodes = p_nodes[p_start:p_stop].reshape(-1, 1)
                    raw = self._align_values(
                        self.func(sub_nodes, *p_args),
                        np_sub * n_gk,
                        nb,
                        device=device,
                    ).reshape(np_sub, n_gk, nb)

                    if torch.is_complex(raw):
                        raw_c = raw.to(complex_dtype)
                        wk_sub = p_wk[p_start:p_stop].to(complex_dtype).unsqueeze(-1)
                        wg_sub = p_wg[p_start:p_stop].to(complex_dtype).unsqueeze(-1)
                    else:
                        raw_c = raw.to(compute_dtype)
                        wk_sub = p_wk[p_start:p_stop].unsqueeze(-1)
                        wg_sub = p_wg[p_start:p_stop].unsqueeze(-1)

                    panel_k = (wk_sub * raw_c).sum(dim=1)
                    panel_g = (wg_sub * raw_c).sum(dim=1)
                    ik_acc = ik_acc + panel_k.sum(dim=0)
                    err_acc = (
                        err_acc
                        + torch.abs(panel_k - panel_g).to(compute_dtype).sum(dim=0)
                    )

                val_chunks.append(ik_acc)
                err_chunks.append(err_acc)
            n_evals += n_pts_total * batch_size

            val_cur = torch.cat(val_chunks, dim=0)
            gk_err = torch.cat(err_chunks, dim=0)

            if n_panels <= 64:
                with torch.no_grad():
                    gk_err, extra_evals = _apply_golden_panel_guard(
                        gk_err,
                        lambda pts: self._align_values(
                            self.func(pts.unsqueeze(1), *sample_params),
                            n_panels,
                            sample_b,
                            device=device,
                        ),
                        boundaries,
                        sample_b,
                        dtype=compute_dtype,
                    )
                    n_evals += extra_evals

            disc_err = (
                torch.maximum(gk_err, torch.abs(val_cur - prev_val).to(compute_dtype))
                if prev_val is not None
                else gk_err
            )
            target = atol_eff + rtol_eff * torch.abs(val_cur).to(compute_dtype)

            confirmed = prev_val is not None or bool(torch.all(disc_err <= 0.01 * target))
            if confirmed and bool(torch.all(disc_err <= target)):
                status, converged = "converged", True
                break

            scale = max(float(torch.max(torch.abs(val_cur)).item()), 1e-300)
            cur_rel = float(torch.max(disc_err).item()) / scale
            if _is_precision_stalled(cur_rel, prev_rel, eps_mach):
                stalled += 1
                if stalled >= 2:
                    status, converged = "precision_stalled", False
                    break
            else:
                stalled = 0
            prev_rel = cur_rel

            if n_panels >= max_panels:
                status, converged = "max_nodes_reached", False
                break

            prev_val = val_cur
            n_panels = min(max_panels, n_panels * 2)

        return val_cur, disc_err, converged, status, n_panels * n_gk, n_evals, n_panels

    def _integrate_adaptive_nd(
        self,
        params_flat: torch.Tensor,
        *,
        rtol_eff: float,
        atol_eff: float,
        n_gauss: int,
        start_panels: int,
        max_panels: int,
        chunk_p: int,
        device: torch.device,
        compute_dtype: torch.dtype,
        complex_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, torch.Tensor, bool, str, int, int, int]:
        """2D/3D composite tensor-product $(G_n, K_{2n+1})$ adaptive refinement."""
        batch_size = int(params_flat.shape[0])
        eps_mach = float(torch.finfo(compute_dtype).eps)
        max_p_nd = max(1, int(round(max_panels ** (1.0 / self.dim))))
        n_panels = max(1, min(int(start_panels), max_p_nd))
        n_gk = 2 * int(n_gauss) + 1

        prev_val: Optional[torch.Tensor] = None
        prev_rel: Optional[float] = None
        stalled = 0
        n_evals = 0
        status = "converged"
        converged = True

        while True:
            coords_k, wk_list, wg_list = [], [], []
            for bounds in self.domain:
                b_lin = torch.linspace(
                    float(bounds[0]),
                    float(bounds[1]),
                    n_panels + 1,
                    device=device,
                    dtype=compute_dtype,
                )
                pn, pwk, pwg = _panel_gk_nodes_weights(b_lin, n_gauss)
                coords_k.append(pn.reshape(-1))
                wk_list.append(pwk.reshape(-1))
                wg_list.append(pwg.reshape(-1))

            n_pts_k, take_k = self._make_grid_chunker(coords_k, wk_list)
            _, take_g = self._make_grid_chunker(coords_k, wg_list)
            pts_chunk = max(
                1,
                min(n_pts_k, elements_budget(device, compute_dtype) // max(1, chunk_p)),
            )

            ik_out = torch.zeros(batch_size, device=device, dtype=complex_dtype)
            ig_out = torch.zeros(batch_size, device=device, dtype=complex_dtype)

            for start_b in range(0, batch_size, chunk_p):
                stop_b = min(batch_size, start_b + chunk_p)
                nb = stop_b - start_b
                p_args = [
                    params_flat[start_b:stop_b, i].unsqueeze(0)
                    for i in range(self.n_params)
                ]
                ik_acc = torch.zeros(nb, device=device, dtype=complex_dtype)
                ig_acc = torch.zeros(nb, device=device, dtype=complex_dtype)
                for s_pt in range(0, n_pts_k, pts_chunk):
                    e_pt = min(n_pts_k, s_pt + pts_chunk)
                    gk_chunk, wk_chunk = take_k(s_pt, e_pt)
                    _, wg_chunk = take_g(s_pt, e_pt)
                    v_args = [gk_chunk[:, d].unsqueeze(1) for d in range(self.dim)]
                    vals = self._align_values(
                        self.func(*v_args, *p_args), e_pt - s_pt, nb, device=device
                    ).to(complex_dtype)
                    ik_acc = ik_acc + wk_chunk.to(complex_dtype) @ vals
                    ig_acc = ig_acc + wg_chunk.to(complex_dtype) @ vals
                ik_out[start_b:stop_b] = ik_acc
                ig_out[start_b:stop_b] = ig_acc

            n_evals += n_pts_k * batch_size
            val_cur = ik_out
            gk_err = torch.abs(ik_out - ig_out).to(compute_dtype)
            disc_err = (
                torch.maximum(gk_err, torch.abs(val_cur - prev_val).to(compute_dtype))
                if prev_val is not None
                else gk_err
            )
            target = atol_eff + rtol_eff * torch.abs(val_cur).to(compute_dtype)
            if prev_val is not None and bool(torch.all(disc_err <= target)):
                status, converged = "converged", True
                break

            scale = max(float(torch.max(torch.abs(val_cur)).item()), 1e-300)
            cur_rel = float(torch.max(disc_err).item()) / scale
            if _is_precision_stalled(cur_rel, prev_rel, eps_mach):
                stalled += 1
                if stalled >= 2:
                    status, converged = "precision_stalled", False
                    break
            else:
                stalled = 0
            prev_rel = cur_rel

            if n_panels >= max_p_nd:
                status, converged = "max_nodes_reached", False
                break

            prev_val = val_cur
            n_panels = min(max_p_nd, n_panels * 2)

        return val_cur, disc_err, converged, status, n_panels * n_gk, n_evals, n_panels

    def integrate_adaptive(
        self,
        params_values=None,
        *,
        rtol: float = 1e-9,
        atol: float = 1e-12,
        n_gauss: int = 7,
        start_panels: int = 4,
        max_panels: int = 4096,
        chunk_size_params: Optional[int] = 256,
        device=None,
        dtype=None,
        on_nonconvergence: str = "warn",
    ) -> IntegrationResult:
        """Adaptive batched $(G_n, K_{2n+1})$ Gauss–Kronrod quadrature for 1D–3D domains.

        Doubles uniform panel subdivisions until the panel-wise Kronrod–Gauss
        discrepancy, inter-level difference, and Golden-ratio anti-aliasing probes
        satisfy ``atol + rtol * |I|``, then checks infinite-endpoint truncation error.

        Examples
        --------
        1D infinite-domain integral with Takahasi–Mori ``double-exponential`` mapping:

        >>> import sympy as sp, torch
        >>> from torchsympy import TorchSymPy
        >>> x, a = sp.symbols("x a", real=True)
        >>> texpr = TorchSymPy().torchify(
        ...     sp.Integral(sp.exp(-a * x**2), (x, -sp.oo, sp.oo)),
        ...     change_of_variables_method="double-exponential",
        ... )
        >>> res = texpr.integrate_adaptive(
        ...     params_values=torch.tensor([[1.0], [4.0]], dtype=torch.float64),
        ...     rtol=1e-10,
        ... )
        >>> res.converged, [round(v, 6) for v in res.real.tolist()]
        (True, [1.772454, 0.886227])

        2D variable-limit triangle ``int_0^1 int_0^{1-x} (x + y) dy dx = 1/3``:

        >>> y = sp.Symbol("y", real=True)
        >>> tri = TorchSymPy().torchify(sp.Integral(x + y, (y, 0, 1 - x), (x, 0, 1)))
        >>> res_2d = tri.integrate_adaptive(rtol=1e-11)
        >>> res_2d.converged, round(float(res_2d.real), 10)
        (True, 0.3333333333)
        """
        if self.dim <= 0:
            raise ValueError(f"self.dim must be positive; got dim={self.dim}")
        if self.dim > 3:
            raise ValueError(
                f"integrate_adaptive supports dim in {{1, 2, 3}} (got dim={self.dim}); "
                "use torchquad_integrate_vectorized with VEGAS/MonteCarlo for d >= 4."
            )

        device, compute_dtype, param_dtype = _resolve_refined_device_dtype(device, dtype)
        complex_dtype = _complex_dtype(compute_dtype)
        rtol_eff = _noise_limited_tol(rtol, compute_dtype)
        atol_eff = max(0.0, float(atol))

        params_flat, batch_shape = self._normalize_params_values(
            params_values, self.n_params, device=device, dtype=param_dtype
        )
        batch_size = int(params_flat.shape[0])
        chunk_p = (
            batch_size if chunk_size_params is None else max(1, int(chunk_size_params))
        )

        solver_fn = (
            self._integrate_adaptive_1d if self.dim == 1 else self._integrate_adaptive_nd
        )
        val_cur, disc_err, converged, status, final_nodes, n_evals, n_panels = solver_fn(
            params_flat,
            rtol_eff=rtol_eff,
            atol_eff=atol_eff,
            n_gauss=n_gauss,
            start_panels=start_panels,
            max_panels=max_panels,
            chunk_p=chunk_p,
            device=device,
            compute_dtype=compute_dtype,
            complex_dtype=complex_dtype,
        )

        re_res = val_cur.real.to(compute_dtype).reshape(batch_shape)
        im_res = val_cur.imag.to(compute_dtype).reshape(batch_shape)
        if bool(torch.all(im_res == 0)):
            im_res = torch.zeros_like(re_res)
        quad_err = disc_err.reshape(batch_shape)

        trunc_err, non_decaying = self.estimate_truncation_error(
            params_values=params_values, device=device, dtype=compute_dtype
        )
        total_err = quad_err + trunc_err if trunc_err is not None else quad_err
        final_target = atol_eff + rtol_eff * torch.sqrt(re_res ** 2 + im_res ** 2)

        if trunc_err is not None and (
            non_decaying or bool(torch.any(trunc_err > final_target))
        ):
            if converged:
                status = "truncation_limited"
                converged = False

        if not converged:
            max_q = float(torch.max(quad_err).item())
            max_t = float(torch.max(trunc_err).item()) if trunc_err is not None else 0.0
            if status == "truncation_limited":
                _handle_nonconvergence(
                    on_nonconvergence,
                    f"Adaptive Gauss-Kronrod quadrature met discretization tolerance "
                    f"(quadrature_error={max_q:.2e}), but endpoint-inset truncation "
                    f"error ({max_t:.2e}) exceeds requested tolerance (rtol={rtol_eff:.2e}, "
                    f"atol={atol_eff:.2e}). Consider change_of_variables_method="
                    f"'double-exponential' or reducing cov_eps.",
                    warning_cls=TruncationWarning,
                )
            else:
                _handle_nonconvergence(
                    on_nonconvergence,
                    f"Adaptive Gauss-Kronrod quadrature exited with status='{status}' "
                    f"at {final_nodes} nodes/axis (max quadrature_error={max_q:.2e}, "
                    f"truncation_error={max_t:.2e}, rtol={rtol_eff:.2e}).",
                    warning_cls=IntegrationWarning,
                )

        result = IntegrationResult(
            real=re_res,
            imag=im_res,
            error_estimate=total_err,
            quadrature_error=quad_err,
            truncation_error=trunc_err,
            converged=converged,
            status=status,
            n_nodes=int(final_nodes),
            n_evaluations=int(n_evals),
            strategy="adaptive-gk",
            details={"n_panels": int(n_panels), "n_gauss": int(n_gauss)},
        )
        self.last_result = result
        return result

    # ------------------------------------------------------------------
    # Batched automatic differentiation
    # ------------------------------------------------------------------
    def torch_differentiate(
        self, domain_points=None, params_values=None, argnums=None
    ):
        """Compute the batched Jacobian of ``self.func`` via ``torch.func.vmap`` + ``jacrev``.

        Examples
        --------
        Differentiate ``f(x; a, b) = a * x**2 + b * x`` with respect to ``(a, b)`` (default
        when parameters exist) or with respect to ``x`` (``argnums=0``):

        >>> import sympy as sp, torch
        >>> from torchsympy import TorchSymPy
        >>> x, a, b = sp.symbols("x a b", real=True)
        >>> texpr = TorchSymPy().torchify(sp.Integral(a * x**2 + b * x, (x, 0, 1)))
        >>> pts = [torch.tensor([2.0, 3.0], dtype=torch.float64)]
        >>> pars = [torch.tensor([5.0, 5.0], dtype=torch.float64), torch.tensor([1.0, 1.0], dtype=torch.float64)]
        >>> da, db = texpr.torch_differentiate(domain_points=pts, params_values=pars)
        >>> da.tolist(), db.tolist()  # df/da = x^2, df/db = x
        ([4.0, 9.0], [2.0, 3.0])
        >>> dx = texpr.torch_differentiate(domain_points=pts, params_values=pars, argnums=0)
        >>> dx.tolist()  # df/dx = 2*a*x + b
        [21.0, 31.0]
        """
        from torch.func import jacrev, vmap

        points = list(domain_points) if domain_points is not None else []
        params = list(params_values) if params_values is not None else []

        if len(points) != self.dim:
            raise ValueError(f"Expected {self.dim} domain_points, got {len(points)}")
        if len(params) != self.n_params:
            raise ValueError(f"Expected {self.n_params} params_values, got {len(params)}")

        all_args = points + params
        if not all_args:
            raise ValueError("No arguments to differentiate.")

        if argnums is None:
            targets = (
                tuple(range(self.dim, self.dim + self.n_params))
                if self.n_params > 0
                else tuple(range(self.dim))
            )
            argnums = targets[0] if len(targets) == 1 else targets

        returns_tuple = isinstance(argnums, (list, tuple))
        if returns_tuple:
            argnums = tuple(argnums)

        tensor_args = [_as_float_tensor(arg) for arg in all_args]
        broadcast_args = torch.broadcast_tensors(*tensor_args)
        batch_shape = broadcast_args[0].shape

        jacobian_fn = jacrev(self.func, argnums=argnums)
        if not batch_shape:
            return jacobian_fn(*broadcast_args)

        flat_args = [arg.reshape(-1) for arg in broadcast_args]
        flat_result = vmap(jacobian_fn)(*flat_args)
        if returns_tuple:
            return tuple(
                part.reshape(batch_shape + part.shape[1:]) for part in flat_result
            )
        return flat_result.reshape(batch_shape + flat_result.shape[1:])


# ============================================================================
# 7. `TorchSymPy`: Symbolic Compiler, Fast-Path Evaluators & `eval_numeric`
# ============================================================================


def _apply_projection(tensor: torch.Tensor, kind: Optional[str]) -> torch.Tensor:
    """Project a real/complex tensor onto its real (``'cos'``/``'re'``) or imaginary part."""
    if kind in ("cos", "re"):
        return tensor.real if torch.is_complex(tensor) else tensor
    if kind in ("sin", "im"):
        return tensor.imag if torch.is_complex(tensor) else torch.zeros_like(tensor)
    return tensor


class TorchSymPy:
    """Symbolic-to-PyTorch quadrature compiler and structure-exploiting evaluator.

    Examples
    --------
    Compile once with :meth:`torchify` and evaluate across a parameter batch, or
    evaluate composite symbolic integrals directly with :meth:`eval_numeric`:

    >>> import sympy as sp, torch
    >>> from torchsympy import TorchSymPy
    >>> x, p = sp.symbols("x p", real=True)
    >>> lt = TorchSymPy()
    >>> texpr = lt.torchify(
    ...     sp.Integral(sp.exp(-p * x**2), (x, -sp.oo, sp.oo)),
    ...     change_of_variables_method="double-exponential",
    ... )
    >>> res = texpr.integrate_adaptive(params_values=torch.tensor([[1.0]], dtype=torch.float64))
    >>> res.converged, round(float(res.real), 6)
    (True, 1.772454)
    >>> round(float(lt.eval_numeric(sp.Integral(sp.cos(x) / sp.sqrt(x**2 + 1), (x, 0, sp.oo)))), 6)
    0.421024
    """

    _lambdify_cache: Dict[Tuple[Any, Any, Tuple[Any, ...]], Callable] = {}
    _LAMBDIFY_CACHE_MAXSIZE = 256

    _COV_ALIASES: Dict[str, str] = {
        "tangent": "tangent",
        "tan": "tangent",
        "algebraic": "algebraic",
        "rational": "algebraic",
        "tanh-sinh": "tanh-sinh",
        "tanh_sinh": "tanh-sinh",
        "tanhsinh": "tanh-sinh",
        "sinh-atanh": "tanh-sinh",
        "sinh_atanh": "tanh-sinh",
        "double-exponential": "double-exponential",
        "double_exponential": "double-exponential",
        "de": "double-exponential",
        "exp-sinh": "double-exponential",
        "exp_sinh": "double-exponential",
        "sinh-sinh": "double-exponential",
        "sinh_sinh": "double-exponential",
    }

    def __init__(
        self,
        *,
        separable_integration: bool = True,
        separable_tol: float = SEPARABLE_TOL,
        separable_start_nodes: int = SEPARABLE_START_NODES,
        separable_max_nodes: int = SEPARABLE_MAX_NODES,
        shift_invariant_integration: bool = True,
        shift_invariant_tol: float = SHIFT_INVARIANT_TOL,
        shift_invariant_start_nodes: int = SHIFT_INVARIANT_START_NODES,
        shift_invariant_max_nodes: int = SHIFT_INVARIANT_MAX_NODES,
        oscillatory_integration: bool = True,
        oscillatory_tol: float = OSCILLATORY_INF_TOL,
        oscillatory_max_panels: int = OSCILLATORY_INF_MAX_PANELS,
        on_nonconvergence: str = "warn",
    ) -> None:
        """Initialise compiler and fast-path tolerances and non-convergence policy.

        Examples
        --------
        >>> lt_strict = TorchSymPy(separable_tol=1e-11, on_nonconvergence="raise")
        >>> lt_strict.on_nonconvergence
        'raise'
        """
        policy = str(on_nonconvergence).strip().lower()
        if policy not in ("warn", "raise", "ignore"):
            raise ValueError(
                f"on_nonconvergence must be 'warn', 'raise', or 'ignore'; got {on_nonconvergence!r}"
            )

        self.separable_integration = bool(separable_integration)
        self.separable_tol = float(separable_tol)
        self.separable_start_nodes = int(separable_start_nodes)
        self.separable_max_nodes = int(separable_max_nodes)
        self.shift_invariant_integration = bool(shift_invariant_integration)
        self.shift_invariant_tol = float(shift_invariant_tol)
        self.shift_invariant_start_nodes = int(shift_invariant_start_nodes)
        self.shift_invariant_max_nodes = int(shift_invariant_max_nodes)
        self.oscillatory_integration = bool(oscillatory_integration)
        self.oscillatory_tol = float(oscillatory_tol)
        self.oscillatory_max_panels = int(oscillatory_max_panels)
        self.on_nonconvergence = policy
        self.last_result: Optional[IntegrationResult] = None

    # ------------------------------------------------------------------
    # Symbolic change-of-variables transformations
    # ------------------------------------------------------------------
    @staticmethod
    def _normalize_cov_method(change_of_variables_method: str) -> str:
        """Resolve a change-of-variables alias to its canonical name.

        Examples
        --------
        >>> TorchSymPy._normalize_cov_method("de")
        'double-exponential'
        >>> TorchSymPy._normalize_cov_method("rational")
        'algebraic'
        >>> TorchSymPy._normalize_cov_method("sinh-atanh")
        'tanh-sinh'
        """
        key = str(change_of_variables_method).strip().lower()
        try:
            return TorchSymPy._COV_ALIASES[key]
        except KeyError:
            raise ValueError(
                "Unknown change_of_variables_method. Expected one of "
                "{'tangent', 'algebraic', 'sinh-atanh' ('tanh-sinh'), 'double-exponential'}. "
                f"Got: {change_of_variables_method}"
            ) from None

    @staticmethod
    def _resolve_cov_eps(
        eps: Union[float, str], method: str, lower_is_inf: bool, upper_is_inf: bool
    ) -> float:
        """Resolve inward endpoint inset ``eps`` (supporting ``'auto'``)."""
        if isinstance(eps, str):
            if eps.strip().lower() != "auto":
                raise ValueError(
                    f"cov_eps must be a non-negative float or 'auto'; got {eps!r}"
                )
            if method == "tangent" and not (lower_is_inf and upper_is_inf):
                return 1e-6
            if method == "tanh-sinh":
                return 1e-11
            return 1e-9

        val = float(eps)
        if val < 0.0 or not math.isfinite(val):
            raise ValueError(f"cov_eps must be a finite non-negative float; got {eps!r}")
        return val

    @staticmethod
    def _de_truncation_window(eps: Union[float, str]) -> float:
        """Select safe float64 half-width ``L`` in ``[2.5, 4.3]`` for ``[-L, L]``."""
        if isinstance(eps, str):
            return 4.2
        eps_clamped = min(max(abs(float(eps)), 1e-15), 0.1)
        target_log_x = 3.2 * math.log(1.0 / eps_clamped)
        raw_l = math.asinh((2.0 / math.pi) * target_log_x)
        return min(4.3, max(2.5, raw_l))

    @staticmethod
    def _inset_open_interval(
        lower: float,
        upper: float,
        eps: float,
        *,
        inset_lower: bool = True,
        inset_upper: bool = True,
    ) -> List[float]:
        """Shrink an interval inward by ``eps`` at its singular open endpoint(s).

        Examples
        --------
        >>> TorchSymPy._inset_open_interval(0.0, 1.0, 1e-4, inset_lower=False, inset_upper=True)
        [0.0, 0.9999]
        """
        lower, upper = float(lower), float(upper)
        eps = min(abs(float(eps)), 0.25 * (upper - lower))
        return [
            lower + eps if inset_lower else lower,
            upper - eps if inset_upper else upper,
        ]

    @staticmethod
    def _is_finite_number(bound) -> bool:
        """Return ``True`` when ``bound`` is a concrete finite number."""
        return _is_finite_bound(bound)

    @staticmethod
    def _map_open_infinite_limit(method: str, t_var: Symbol, lower, upper):
        """Build ``(mapped_expr, open_interval, lower_singular, upper_singular)``."""
        both_inf = lower == -oo and upper == oo
        if method == "tangent":
            if both_inf:
                return tan(t_var), (float(-pi / 2), float(pi / 2)), True, True
            if upper == oo:
                return lower + tan(t_var) ** 2, (0.0, float(pi / 2)), False, True
            if lower == -oo:
                return upper - tan(t_var) ** 2, (0.0, float(pi / 2)), False, True
        elif method == "algebraic":
            if both_inf:
                return t_var / (1 - t_var ** 2), (-1.0, 1.0), True, True
            if upper == oo:
                return lower + t_var / (1 - t_var), (0.0, 1.0), False, True
            if lower == -oo:
                return upper - t_var / (1 - t_var), (0.0, 1.0), False, True
        else:  # "tanh-sinh" / "sinh-atanh"
            core = sinh(atanh(t_var))
            if both_inf:
                return core, (-1.0, 1.0), True, True
            if upper == oo:
                return lower + core ** 2, (0.0, 1.0), False, True
            if lower == -oo:
                return upper - core ** 2, (0.0, 1.0), False, True

        raise ValueError(f"Unexpected limit pattern in {method} transform: ({lower}, {upper})")

    def _transform_limit_with_method(
        self,
        variable,
        lower,
        upper,
        *,
        change_of_variables_method: str,
        eps: Union[float, str],
    ):
        """Transform one integration limit into ``(new_var, mapped_expr, jacobian, domain, meta)``.

        Examples
        --------
        >>> import sympy as sp
        >>> x, y = sp.symbols("x y", real=True)
        >>> lt = TorchSymPy()
        >>> u_y, mapped, jac, dom, meta = lt._transform_limit_with_method(
        ...     y, 0, 1 - x, change_of_variables_method="tangent", eps=1e-7
        ... )
        >>> mapped, jac, dom, meta["method"]
        (u_y*(1 - x), 1 - x, [0.0, 1.0], 'affine')
        """
        method = self._normalize_cov_method(change_of_variables_method)
        lower_is_inf = lower in (-oo, oo)
        upper_is_inf = upper in (-oo, oo)

        # Case 1: Finite numeric or symbolic limits
        if not lower_is_inf and not upper_is_inf:
            if self._is_finite_number(lower) and self._is_finite_number(upper):
                dom = [float(lower), float(upper)]
                meta = {
                    "is_infinite": False,
                    "method": "identity",
                    "lower_is_inf": False,
                    "upper_is_inf": False,
                    "open_interval": tuple(dom),
                    "inset_eps": 0.0,
                }
                return variable, variable, Integer(1), dom, meta

            u_var = Symbol(f"u_{variable.name}", real=True)
            width = upper - lower
            mapped = lower + width * u_var
            meta = {
                "is_infinite": False,
                "method": "affine",
                "lower_is_inf": False,
                "upper_is_inf": False,
                "open_interval": (0.0, 1.0),
                "inset_eps": 0.0,
            }
            return u_var, mapped, width, [0.0, 1.0], meta

        t_var = Symbol(f"t_{variable.name}", real=True)

        # Case 2: Takahasi–Mori double-exponential transformation onto [-L, L]
        if method == "double-exponential":
            half_pi_sinh = (pi / 2) * sinh(t_var)
            if lower == -oo and upper == oo:
                mapped = sinh(half_pi_sinh)
                jacobian = diff(mapped, t_var)
            elif upper == oo:
                mapped = lower + sympy_exp(half_pi_sinh)
                jacobian = diff(mapped, t_var)
            elif lower == -oo:
                mapped = upper - sympy_exp(half_pi_sinh)
                jacobian = -diff(mapped, t_var)
            else:
                raise ValueError(
                    f"Unexpected limit pattern in double-exponential transform: ({lower}, {upper})"
                )
            win = self._de_truncation_window(eps)
            meta = {
                "is_infinite": True,
                "method": "double-exponential",
                "lower_is_inf": True,
                "upper_is_inf": True,
                "open_interval": (-math.inf, math.inf),
                "inset_eps": 0.0,
                "de_window": win,
            }
            return t_var, mapped, jacobian, [-win, win], meta

        # Case 3: Open-interval infinite transformations (tangent, algebraic, tanh-sinh)
        eps_val = self._resolve_cov_eps(eps, method, lower_is_inf, upper_is_inf)
        mapped, open_interval, l_sing, u_sing = self._map_open_infinite_limit(
            method, t_var, lower, upper
        )
        raw_jac = diff(mapped, t_var)
        jacobian = -raw_jac if (lower == -oo and upper != oo) else raw_jac
        domain = self._inset_open_interval(
            open_interval[0],
            open_interval[1],
            eps_val,
            inset_lower=l_sing,
            inset_upper=u_sing,
        )
        eff_eps = min(abs(eps_val), 0.25 * (open_interval[1] - open_interval[0]))
        meta = {
            "is_infinite": True,
            "method": method,
            "lower_is_inf": l_sing,
            "upper_is_inf": u_sing,
            "open_interval": open_interval,
            "inset_eps": eff_eps,
        }
        return t_var, mapped, jacobian, domain, meta

    # ------------------------------------------------------------------
    # `lambdify` & nested definite integral compilation
    # ------------------------------------------------------------------
    def _default_modules(self) -> List[Dict[str, Any]]:
        """Default SymPy-to-PyTorch ``lambdify`` modules (override in subclasses to extend)."""
        return [_default_module_mapping()]

    def _merge_lambdify_modules(self, modules, extra_mapping):
        """Prepend ``extra_mapping`` at highest priority ahead of ``modules``."""
        if not extra_mapping:
            return modules
        if modules is None:
            modules = self._default_modules()
        if isinstance(modules, (list, tuple)):
            return [dict(extra_mapping), *modules]
        return [dict(extra_mapping), modules]

    def _lambdify(self, args, expr, modules, *, cacheable: bool):
        """Compile ``expr`` with ``lambdify``, memoising stateless default-module builds."""
        if not cacheable:
            return lambdify(args, expr, modules=modules)

        key = (type(self), expr, tuple(args))
        cached = self._lambdify_cache.get(key)
        if cached is None:
            cached = lambdify(args, expr, modules=modules)
            if len(self._lambdify_cache) >= self._LAMBDIFY_CACHE_MAXSIZE:
                self._lambdify_cache.clear()
            self._lambdify_cache[key] = cached
        return cached

    def _build_nested_definite_integral_callable(
        self, texpr: TorchExpr, n_params: int, *, inner_N: int = 61
    ):
        """Wrap an inner ``TorchExpr`` as a batched PyTorch callable for outer ``lambdify``."""

        def eval_nested(*args):
            if len(args) != n_params:
                raise ValueError(
                    f"Expected {n_params} nested integral params; got {len(args)}"
                )

            def combine(re_val, im_val):
                return re_val + 1j * im_val if bool(torch.any(im_val != 0)) else re_val

            if n_params == 0:
                return combine(*texpr.torch_integrate_batched(N=inner_N))

            tensors = torch.broadcast_tensors(*[_as_float_tensor(arg) for arg in args])
            batch_shape = tuple(tensors[0].shape)
            device = tensors[0].device
            dtype = torch.promote_types(
                tensors[0].dtype,
                torch.float32 if device.type == "cuda" else torch.float64,
            )
            params = torch.stack([t.reshape(-1) for t in tensors], dim=-1)
            re_val, im_val = texpr.torch_integrate_batched(
                params_values=params, N=inner_N, device=device, dtype=dtype
            )
            return combine(re_val, im_val).reshape(batch_shape)

        return eval_nested

    def _replace_nested_definite_integrals(
        self,
        expr,
        *,
        inner_N: int = 61,
        change_of_variables_method: str = "tangent",
        cov_eps: float = 1e-7,
    ):
        """Recursively replace inner definite ``Integral`` nodes with batched callables."""
        if not hasattr(expr, "has") or not expr.has(Integral):
            return expr, {}

        expr_work = expr
        nested_mapping: Dict[str, Callable] = {}
        counter = 0

        while expr_work.has(Integral):
            leaf_integrals = [
                node
                for node in expr_work.atoms(Integral)
                if not node.function.has(Integral)
            ]
            if not leaf_integrals:
                break

            for inner_integral in leaf_integrals:
                for limit in inner_integral.limits:
                    if len(limit) != 3:
                        raise ValueError(
                            "The integrand must not contain unevaluated indefinite integrals. "
                            f"Found nested integral with non-definite limit: {inner_integral}"
                        )

                integration_vars = {limit[0] for limit in inner_integral.limits}
                param_symbols = sorted(
                    inner_integral.free_symbols - integration_vars,
                    key=lambda sym: sym.name,
                )
                nested_texpr = self.torchify(
                    inner_integral,
                    params=param_symbols,
                    change_of_variables_method=change_of_variables_method,
                    cov_eps=cov_eps,
                )
                nested_name = f"_nested_definite_integral_{counter}"
                counter += 1

                nested_mapping[nested_name] = self._build_nested_definite_integral_callable(
                    nested_texpr, len(param_symbols), inner_N=inner_N
                )
                expr_work = expr_work.xreplace(
                    {inner_integral: Function(nested_name)(*param_symbols)}
                )

        if expr_work.has(Integral):
            raise ValueError(
                "The integrand must not contain unevaluated integrals. "
                "Only nested definite integrals are supported."
            )
        return expr_work, nested_mapping

    @staticmethod
    def _absorb_scalar_mul_into_integral(expr_candidate):
        """Rewrite ``prefactor * Integral(f, ...)`` into ``Integral(prefactor * f, ...)``."""
        if not isinstance(expr_candidate, Mul):
            return expr_candidate

        integral_factors = [arg for arg in expr_candidate.args if isinstance(arg, Integral)]
        if len(integral_factors) != 1:
            return expr_candidate

        integral_factor = integral_factors[0]
        prefactor = Mul(*[arg for arg in expr_candidate.args if arg is not integral_factor])
        dummy_vars = {limit[0] for limit in integral_factor.limits}
        if not prefactor.free_symbols.isdisjoint(dummy_vars):
            return expr_candidate

        return Integral(prefactor * integral_factor.function, *integral_factor.limits)

    @classmethod
    def _extract_integral(cls, expr):
        """Extract an ``Integral`` from ``expr`` (including ``Eq`` RHS and scalar prefactors).

        Examples
        --------
        >>> import sympy as sp
        >>> x, y = sp.symbols("x y", real=True)
        >>> extracted = TorchSymPy._extract_integral(sp.Eq(y, 2 * sp.Integral(sp.exp(-x), (x, 0, 1))))
        >>> extracted.function
        2*exp(-x)
        """
        if isinstance(expr, Integral):
            return expr
        if isinstance(expr, Eq):
            if isinstance(expr.rhs, Integral):
                return expr.rhs
            candidate = cls._absorb_scalar_mul_into_integral(expr.rhs)
            return candidate if isinstance(candidate, Integral) else None
        candidate = cls._absorb_scalar_mul_into_integral(expr)
        return candidate if isinstance(candidate, Integral) else None

    # ------------------------------------------------------------------
    # Public compilation API (`torchify` and `torchify_callable`)
    # ------------------------------------------------------------------
    def torchify(
        self,
        expr,
        *,
        variables=None,
        limits=None,
        params=None,
        modules=None,
        change_of_variables_method: str = "tangent",
        cov_eps: Union[float, str] = 1e-7,
    ):
        """Compile a SymPy expression, ``Integral``, or ``Eq`` to PyTorch.

        Applies infinite-domain or variable-limit transformations symbolically once,
        multiplies by the analytic Jacobian, compiles nested definite integrals, and
        returns a :class:`TorchExpr` (if ``limits`` are present) or a plain callable.

        Examples
        --------
        Compile a plain symbolic expression into a differentiable PyTorch function:

        >>> import sympy as sp, torch
        >>> from torchsympy import TorchSymPy
        >>> x, k = sp.symbols("x k", real=True)
        >>> lt = TorchSymPy()
        >>> fn = lt.torchify(sp.sin(k * x), variables=[x, k])
        >>> round(float(fn(torch.tensor(0.5), torch.tensor(math.pi))), 6)
        1.0

        Compile an infinite-domain ``Integral`` with ``double-exponential`` CoV:

        >>> texpr = lt.torchify(
        ...     sp.Integral(1 / (1 + x**2), (x, -sp.oo, sp.oo)),
        ...     change_of_variables_method="double-exponential",
        ... )
        >>> res = texpr.integrate_adaptive(rtol=1e-11)
        >>> res.converged, round(float(res.real), 10)
        (True, 3.1415926536)

        Compile a 3D variable-limit simplex ``int_0^1 int_0^x int_0^y dz dy dx = 1/6``:

        >>> y, z = sp.symbols("y z", real=True)
        >>> simplex = lt.torchify(sp.Integral(1, (z, 0, y), (y, 0, x), (x, 0, 1)))
        >>> re, _ = simplex.torch_integrate_batched(method="gauss-legendre", N=11)
        >>> round(float(re), 12)
        0.166666666667
        """
        integral = self._extract_integral(expr)
        nested_modules: Dict[str, Callable] = {}

        if integral is not None:
            base_expr = integral.function
            if base_expr.has(Integral):
                base_expr, nested_modules = self._replace_nested_definite_integrals(
                    base_expr,
                    change_of_variables_method=change_of_variables_method,
                    cov_eps=cov_eps,
                )
            if limits is None:
                limits = list(integral.limits)
            if variables is None:
                variables = [limit[0] for limit in limits]
        else:
            base_expr = expr

        if variables is None:
            raise ValueError("'variables' must be provided when expr is not an Integral")

        use_default_modules = modules is None
        if use_default_modules:
            modules = self._default_modules()
        modules = self._merge_lambdify_modules(modules, nested_modules)
        cacheable = use_default_modules and not nested_modules

        variables = list(variables)
        if limits is None:
            return self._lambdify(tuple(variables), base_expr, modules, cacheable=cacheable)

        for limit in limits:
            if len(limit) != 3:
                raise ValueError(
                    f"Expected definite limits (var, lower, upper); got {limit}"
                )
        limit_map = {limit[0]: (limit[1], limit[2]) for limit in limits}
        missing = [v for v in variables if v not in limit_map]
        if missing:
            raise ValueError(f"No integration limits given for {missing}")

        new_vars: List[Symbol] = []
        domain: List[List[float]] = []
        cov_metadata: List[Dict[str, Any]] = []
        substitutions: List[Tuple[Symbol, Any]] = []
        jacobian = Integer(1)

        for variable in variables:
            lower, upper = limit_map[variable]
            (
                new_var,
                mapped_expr,
                jacobian_expr,
                domain_entry,
                axis_meta,
            ) = self._transform_limit_with_method(
                variable,
                lower,
                upper,
                change_of_variables_method=change_of_variables_method,
                eps=cov_eps,
            )
            new_vars.append(new_var)
            domain.append(domain_entry)
            cov_metadata.append(axis_meta)
            if new_var != variable:
                substitutions.append((variable, mapped_expr))
            jacobian = jacobian * jacobian_expr

        # Sequential substitution ordered innermost-first so variable-dependent
        # outer limits (e.g. simplex bounds) are properly transformed.
        expr_work = base_expr * jacobian
        for variable, mapped_expr in substitutions:
            expr_work = expr_work.subs(variable, mapped_expr)

        if params is None:
            params = sorted(expr_work.free_symbols - set(new_vars), key=lambda s: s.name)
        else:
            params = list(params)

        arglist = tuple(new_vars) + tuple(params)
        func = self._lambdify(arglist, expr_work, modules, cacheable=cacheable)

        return TorchExpr(
            func=func,
            domain=domain,
            dim=len(new_vars),
            n_params=len(params),
            sympy_integrand=expr_work,
            sympy_integral=integral,
            variables=new_vars,
            cov_metadata=cov_metadata,
        )

    def torchify_callable(
        self, integrand: Callable, domain: List[List[float]], n_params: int = 0
    ) -> TorchExpr:
        """Wrap an existing Python/PyTorch callable directly into a ``TorchExpr``.

        Examples
        --------
        >>> import torch
        >>> from torchsympy import TorchSymPy
        >>> texpr = TorchSymPy().torchify_callable(
        ...     lambda x, a: torch.exp(-a * x**2), domain=[[0.0, 1.0]], n_params=1
        ... )
        >>> res = texpr.integrate_adaptive(
        ...     params_values=torch.tensor([[0.0], [1.0]], dtype=torch.float64), rtol=1e-10
        ... )
        >>> res.converged, [round(v, 6) for v in res.real.tolist()]
        (True, [1.0, 0.746824])
        """
        if not callable(integrand):
            raise TypeError("integrand must be callable")
        if n_params < 0:
            raise ValueError(f"n_params must be non-negative; got {n_params}")
        clean_domain = [[float(a), float(b)] for a, b in domain]
        if not clean_domain:
            raise ValueError("domain must contain at least one [a, b] pair")

        return TorchExpr(
            func=integrand,
            domain=clean_domain,
            dim=len(clean_domain),
            n_params=n_params,
        )

    @staticmethod
    def _split_params_for_lambdify(params_values, n_params: int) -> List[Any]:
        """Unpack ``params_values`` into a list of ``n_params`` per-symbol entries."""
        if params_values is None:
            return []
        if torch.is_tensor(params_values) or isinstance(params_values, np.ndarray):
            tensor = torch.as_tensor(params_values)
            if tensor.ndim > 0 and tensor.shape[-1] == n_params:
                return [tensor[..., idx] for idx in range(n_params)]
            if n_params == 1:
                return [tensor]
            raise ValueError(
                f"params_values must have last dimension n_params={n_params}; "
                f"got shape {tuple(tensor.shape)}"
            )
        if not isinstance(params_values, (list, tuple)):
            params_values = [params_values]
        params_list = list(params_values)
        if len(params_list) != n_params:
            raise ValueError(f"Expected {n_params} params; got {len(params_list)}")
        return params_list

    # ------------------------------------------------------------------
    # Fast Path 1: Separable 1D Gauss–Kronrod factorisation
    # ------------------------------------------------------------------
    @staticmethod
    def _quadrature_1d_gk(
        func,
        lower: float,
        upper: float,
        param_columns: Sequence[torch.Tensor],
        n_panels: int,
        n_gauss: int,
        *,
        device: torch.device,
        dtype: torch.dtype,
        max_values: Optional[int] = None,
    ) -> Tuple[torch.Tensor, torch.Tensor, int]:
        """Evaluate composite $(G_n, K_{2n+1})$ across ``n_panels`` uniform panels on ``[lower, upper]``."""
        boundaries = torch.linspace(
            float(lower), float(upper), int(n_panels) + 1, device=device, dtype=dtype
        )
        p_nodes, p_wk, p_wg = _panel_gk_nodes_weights(boundaries, n_gauss)
        n_gk = 2 * int(n_gauss) + 1
        total_nodes = int(n_panels) * n_gk
        flat_nodes = p_nodes.reshape(total_nodes, 1)

        n_values = int(param_columns[0].numel()) if param_columns else 1
        budget = max(1, elements_budget(device, dtype) // max(1, total_nodes))
        if max_values is not None:
            budget = max(1, min(budget, int(max_values)))

        def evaluate(start: int, stop: int) -> Tuple[torch.Tensor, torch.Tensor]:
            nb = stop - start
            args = [col[start:stop].unsqueeze(0) for col in param_columns]
            vals = func(flat_nodes, *args)
            vals = _broadcast_values(
                vals, (total_nodes, nb), device=device, dtype=dtype
            ).reshape(n_panels, n_gk, nb)
            wk_cast = p_wk.to(vals.dtype).unsqueeze(-1)
            wg_cast = p_wg.to(vals.dtype).unsqueeze(-1)
            panel_k = (wk_cast * vals).sum(dim=1)
            panel_g = (wg_cast * vals).sum(dim=1)
            return panel_k.sum(dim=0), torch.abs(panel_k - panel_g).to(dtype).sum(dim=0)

        pieces = _chunked_with_oom_retry(
            n_values,
            budget,
            evaluate,
            label=f"separable 1D Gauss-Kronrod quadrature with {total_nodes} nodes",
            device=device,
        )
        ik_all = torch.cat([p[0] for p in pieces], dim=0)
        err_all = torch.cat([p[1] for p in pieces], dim=0)
        return ik_all, err_all, total_nodes * n_values

    @staticmethod
    def _estimate_1d_nyquist_panels(
        func: Callable,
        phase_deriv_func: Optional[Callable],
        lower: float,
        upper: float,
        sample_args: Sequence[torch.Tensor],
        sample_b: int,
        *,
        device: torch.device,
        dtype: torch.dtype,
    ) -> Tuple[int, int]:
        """Estimate required Nyquist panel count from symbolic phase' and Golden-ratio probes."""
        width = abs(float(upper) - float(lower))
        est_cycles = 0.0

        if phase_deriv_func is not None and width > 0:
            with torch.no_grad():
                probe_x = torch.linspace(
                    float(lower), float(upper), 33, device=device, dtype=dtype
                ).unsqueeze(1)
                dphi = phase_deriv_func(probe_x, *sample_args)
                if not torch.is_tensor(dphi):
                    dphi = torch.as_tensor(dphi, device=device, dtype=dtype)
                max_omega = float(torch.max(torch.abs(dphi)).item())
                if math.isfinite(max_omega):
                    est_cycles = max_omega * width / (2.0 * math.pi)

        n_probe = 64
        with torch.no_grad():
            pts_p = _golden_quasi_uniform_points(
                lower, upper, n_probe, device=device, dtype=dtype
            )
            vals_p = _broadcast_values(
                func(pts_p.unsqueeze(1), *sample_args),
                (n_probe, sample_b),
                device=device,
                dtype=dtype,
            )
            flips = _count_sign_flips(vals_p, include_imag=False)
            est_cycles = max(est_cycles, 0.5 * flips)

        nyquist_panels = int(math.ceil(max(1.0, est_cycles / 2.0)))
        return nyquist_panels, n_probe * sample_b

    def _quadrature_1d_refined(
        self,
        func,
        lower: float,
        upper: float,
        param_columns: Sequence[torch.Tensor],
        *,
        phase_deriv_func: Optional[Callable] = None,
        device: torch.device,
        dtype: torch.dtype,
        label: Any,
        max_values: Optional[int] = None,
        policy: str = "warn",
    ) -> Tuple[torch.Tensor, Dict[str, Any]]:
        """Adaptive 1D composite $(G_7, K_{15})$ refinement with Nyquist & Golden-ratio guards."""
        n_gauss = 7
        n_gk = 2 * n_gauss + 1
        max_panels = max(1, int(math.ceil(self.separable_max_nodes / n_gk)))
        base_panels = max(
            1, int(math.ceil(max(n_gk, int(self.separable_start_nodes)) / n_gk))
        )
        width = abs(float(upper) - float(lower))

        n_values = int(param_columns[0].numel()) if param_columns else 1
        sample_b = min(n_values, 16)
        sample_idx = (
            torch.linspace(0, n_values - 1, sample_b, device=device).long()
            if n_values > 0
            else torch.zeros(1, device=device, dtype=torch.long)
        )
        sample_args = [col[sample_idx].unsqueeze(0) for col in param_columns]

        nyquist_panels, n_evals = self._estimate_1d_nyquist_panels(
            func,
            phase_deriv_func,
            lower,
            upper,
            sample_args,
            sample_b,
            device=device,
            dtype=dtype,
        )
        n_panels = max(base_panels, nyquist_panels)
        n_panels = min(max_panels, 1 << max(0, int(math.ceil(math.log2(max(1, n_panels))))))

        tol = _noise_limited_tol(self.separable_tol, dtype)
        eps_mach = float(torch.finfo(dtype).eps)
        previous: Optional[torch.Tensor] = None
        previous_rel: Optional[float] = None
        stalled = 0
        status = "converged"
        converged = True

        while True:
            value, gk_err, step_evals = self._quadrature_1d_gk(
                func,
                lower,
                upper,
                param_columns,
                n_panels,
                n_gauss,
                device=device,
                dtype=dtype,
                max_values=max_values,
            )
            n_evals += step_evals

            if n_panels <= 64 and width > 0:
                with torch.no_grad():
                    boundaries = torch.linspace(
                        float(lower), float(upper), n_panels + 1, device=device, dtype=dtype
                    )
                    gk_err, extra_evals = _apply_golden_panel_guard(
                        gk_err,
                        lambda pts: _broadcast_values(
                            func(pts.unsqueeze(1), *sample_args),
                            (n_panels, sample_b),
                            device=device,
                            dtype=dtype,
                        ),
                        boundaries,
                        sample_b,
                        dtype=dtype,
                    )
                    n_evals += extra_evals

            disc_err = (
                torch.maximum(gk_err, torch.abs(value - previous).to(dtype))
                if previous is not None
                else gk_err
            )
            scale = torch.clamp(torch.max(torch.abs(value)), min=1e-300)
            confirmed = previous is not None or bool(
                torch.max(disc_err) <= 0.01 * tol * scale
            )
            if confirmed and bool(torch.max(disc_err) <= tol * scale):
                status, converged = "converged", True
                break

            relative = float(torch.max(disc_err).item()) / float(scale.item())
            if _is_precision_stalled(relative, previous_rel, eps_mach):
                stalled += 1
                if stalled >= 2:
                    status, converged = "precision_stalled", False
                    _handle_nonconvergence(
                        policy,
                        f"Separable quadrature over '{label}' reached floating-point "
                        f"precision floor at {n_panels * n_gk} nodes (relative error "
                        f"{relative:.2e} > tolerance {tol:.2e}); use dtype=torch.float64 "
                        f"for tighter accuracy.",
                    )
                    break
            else:
                stalled = 0
            previous_rel = relative

            if n_panels >= max_panels:
                status, converged = "max_nodes_reached", False
                _handle_nonconvergence(
                    policy,
                    f"Separable quadrature over '{label}' did not converge within "
                    f"separable_max_nodes ({n_panels * n_gk} nodes used; estimated "
                    f"relative error {relative:.2e}, tolerance {tol:.2e}).",
                )
                break

            previous = value
            n_panels = min(max_panels, n_panels * 2)

        return value, {
            "error": disc_err,
            "converged": converged,
            "status": status,
            "n_nodes": int(n_panels * n_gk),
            "n_evaluations": int(n_evals),
            "n_panels": int(n_panels),
        }

    def _evaluate_separable_integral(
        self,
        integral,
        free_symbols,
        params_list,
        *,
        dtype=None,
        device=None,
        chunk_size_params=None,
        on_nonconvergence: Optional[str] = None,
        **unused_solver_kwargs,
    ) -> Optional[Tuple[torch.Tensor, IntegrationResult]]:
        """Evaluate a separable multi-dimensional integral as a product of 1D GK factors.

        Examples
        --------
        >>> import sympy as sp
        >>> x, y = sp.symbols("x y", real=True)
        >>> val, info = TorchSymPy()._evaluate_separable_integral(
        ...     sp.Integral(sp.sin(x + y), (x, 0, sp.pi / 2), (y, 0, sp.pi / 2)), [], []
        ... )
        >>> info.strategy, info.converged, round(float(val), 10)
        ('separable', True, 2.0)
        """
        if not getattr(self, "separable_integration", True):
            return None
        plan = _separable_plan(integral)
        if plan is None:
            return None

        policy = self.on_nonconvergence if on_nonconvergence is None else on_nonconvergence
        max_values = _explicit_chunk_size(chunk_size_params)
        device, compute_dtype, _ = _resolve_refined_device_dtype(device, dtype)

        prepared = _prepare_real_param_batch(
            free_symbols, params_list, device=device, dtype=compute_dtype
        )
        if prepared is None:
            return None
        _tensors, batch_shape, n_values, flat = prepared

        def compile_cached(expression, arguments):
            return self._lambdify(
                tuple(arguments), expression, self._default_modules(), cacheable=True
            )

        factor_values: List[torch.Tensor] = []
        factor_errors: List[torch.Tensor] = []
        all_converged = True
        worst_status = "converged"
        max_axis_nodes = 0
        total_evals = 0

        for factor in plan.factors:
            used = sorted(
                (factor.amplitude.free_symbols | factor.phase.free_symbols)
                - {factor.variable},
                key=lambda sym: sym.name,
            )
            if any(sym not in flat for sym in used):
                return None

            integrand = factor.amplitude
            phase_deriv_fn = None
            if factor.phase != 0:
                integrand = integrand * sympy_exp(sympy_I * factor.phase)
                phase_deriv_fn = compile_cached(
                    diff(factor.phase, factor.variable), (factor.variable, *used)
                )
            func = compile_cached(integrand, (factor.variable, *used))

            if used:
                stacked = torch.stack([flat[sym] for sym in used], dim=1)
                unique, inverse = torch.unique(stacked, dim=0, return_inverse=True)
                columns = [unique[:, idx].contiguous() for idx in range(len(used))]
            else:
                columns, inverse = [], None

            value, meta = self._quadrature_1d_refined(
                func,
                factor.lower,
                factor.upper,
                columns,
                phase_deriv_func=phase_deriv_fn,
                device=device,
                dtype=compute_dtype,
                label=factor.variable,
                max_values=max_values,
                policy=policy,
            )
            err_vec = meta["error"]
            if inverse is not None:
                value, err_vec = value[inverse], err_vec[inverse]
            else:
                value, err_vec = value.expand(n_values), err_vec.expand(n_values)

            factor_values.append(value)
            factor_errors.append(err_vec)
            max_axis_nodes = max(max_axis_nodes, meta["n_nodes"])
            total_evals += meta["n_evaluations"]
            if not meta["converged"]:
                all_converged = False
                worst_status = meta["status"]

        total = torch.ones(n_values, device=device, dtype=compute_dtype)
        for val in factor_values:
            total = total * val

        # First-order product error bound: sum_i |err_i| * prod_{j != i} |val_j|
        total_err = torch.zeros(n_values, device=device, dtype=compute_dtype)
        for i, err_i in enumerate(factor_errors):
            cofactor_mag = torch.ones(n_values, device=device, dtype=compute_dtype)
            for j, val_j in enumerate(factor_values):
                if i != j:
                    cofactor_mag = cofactor_mag * torch.abs(val_j).to(compute_dtype)
            total_err = total_err + err_i * cofactor_mag

        coefficient = plan.coeff
        if plan.const_phase != 0:
            coefficient = coefficient * sympy_exp(sympy_I * plan.const_phase)
        if coefficient != 1:
            used = sorted(coefficient.free_symbols, key=lambda sym: sym.name)
            if any(sym not in flat for sym in used):
                return None
            coeff_val = compile_cached(coefficient, used)(*[flat[sym] for sym in used])
            if not torch.is_tensor(coeff_val):
                coeff_val = torch.as_tensor(coeff_val, device=device)
            total = total * coeff_val
            total_err = total_err * torch.abs(coeff_val).to(compute_dtype)

        total = _apply_projection(_apply_projection(total, plan.trig), plan.outer)
        out = torch.broadcast_to(total.reshape(-1), (n_values,)).reshape(batch_shape)
        err_out = torch.broadcast_to(total_err.reshape(-1), (n_values,)).reshape(batch_shape)
        re_t, im_t = _split_real_imag(out, dtype=compute_dtype)

        info = IntegrationResult(
            real=re_t,
            imag=im_t,
            error_estimate=err_out,
            quadrature_error=err_out,
            truncation_error=None,
            converged=all_converged,
            status=worst_status,
            n_nodes=max_axis_nodes,
            n_evaluations=total_evals,
            strategy="separable",
            details={"n_factors": len(plan.factors)},
        )
        return out, info

    # ------------------------------------------------------------------
    # Fast Path 2: Shift-invariant (convolution) cumulative GK panels
    # ------------------------------------------------------------------
    @staticmethod
    def _subdivide_wide_panels(
        axis_boundaries: np.ndarray,
        lower_idx: np.ndarray,
        upper_idx: np.ndarray,
        max_panel_width: float,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Subdivide panels wider than ``max_panel_width`` while keeping exact corner indices."""
        widths = np.diff(axis_boundaries)
        if max_panel_width <= 0 or np.all(widths <= max_panel_width):
            return axis_boundaries, lower_idx, upper_idx

        splits = np.maximum(1, np.ceil(widths / max_panel_width).astype(np.int64))
        offsets = np.concatenate(([0], np.cumsum(splits)))
        pieces = [
            np.linspace(
                axis_boundaries[j], axis_boundaries[j + 1], int(splits[j]), endpoint=False
            )
            for j in range(len(widths))
        ]
        pieces.append(np.array([axis_boundaries[-1]], dtype=np.float64))
        return np.concatenate(pieces), offsets[lower_idx], offsets[upper_idx]

    def _build_shift_invariant_panels(
        self,
        plan: _ShiftInvariantPlan,
        func: Callable,
        flat: Dict[Symbol, torch.Tensor],
        scalars: Sequence[torch.Tensor],
        n_values: int,
        *,
        device: torch.device,
        compute_dtype: torch.dtype,
    ) -> Optional[Tuple[List[torch.Tensor], List[Tuple[torch.Tensor, torch.Tensor]], int, int]]:
        """Build wavenumber-refined panel boundaries and corner lookup indices."""
        raw_bounds: List[np.ndarray] = []
        raw_indices: List[Tuple[np.ndarray, np.ndarray]] = []
        for axis in plan.axes:
            param = flat[axis.parameter]
            corners = torch.cat(
                [axis.sign * param + axis.offset_lower, axis.sign * param + axis.offset_upper]
            )
            axis_boundaries, inverse = _panel_boundaries(
                corners.detach().cpu().numpy().astype(np.float64)
            )
            if axis_boundaries.size < 2:
                return None
            inv_arr = np.asarray(inverse, dtype=np.int64).reshape(-1)
            raw_bounds.append(axis_boundaries)
            raw_indices.append((inv_arr[:n_values], inv_arr[n_values:]))

        total_evals = 0
        boundaries: List[torch.Tensor] = []
        indices: List[Tuple[torch.Tensor, torch.Tensor]] = []
        n_panels = 1
        n_probe = 2048

        with torch.no_grad():
            mids = [0.5 * float(rb[0] + rb[-1]) for rb in raw_bounds]
            max_bound_panels = 512 if len(raw_bounds) == 2 else 4096
            for ax_i, (rb, (low_i, high_i)) in enumerate(zip(raw_bounds, raw_indices)):
                span = float(rb[-1] - rb[0])
                max_w = span
                if span > 0:
                    line = torch.linspace(
                        float(rb[0]), float(rb[-1]), n_probe, device=device, dtype=compute_dtype
                    )
                    probe_args = [
                        line if j == ax_i else torch.full_like(line, mids[j])
                        for j in range(len(raw_bounds))
                    ]
                    p_val = _broadcast_values(
                        func(*probe_args, *scalars),
                        (n_probe,),
                        device=device,
                        dtype=compute_dtype,
                    )
                    total_evals += n_probe

                    re_v = p_val.real if torch.is_complex(p_val) else p_val
                    flips = int((re_v[:-1] * re_v[1:] < 0).sum().item())
                    if torch.is_complex(p_val):
                        flips = max(
                            flips, int((p_val.imag[:-1] * p_val.imag[1:] < 0).sum().item())
                        )
                    mag = torch.clamp(torch.abs(p_val), min=1e-300)
                    phase_var = float(
                        (torch.abs(p_val[1:] - p_val[:-1]) / mag[:-1]).sum().item()
                    )
                    est_cycles = max(0.5 * flips, phase_var / (2.0 * math.pi))
                    if est_cycles > 1.0:
                        target_panels = min(
                            max_bound_panels, int(math.ceil(est_cycles / 1.5))
                        )
                        max_w = max(span / max_bound_panels, span / max(1, target_panels))

                ref_b, ref_low, ref_high = self._subdivide_wide_panels(
                    rb, low_i, high_i, max_w
                )
                n_panels *= ref_b.size - 1
                boundaries.append(torch.as_tensor(ref_b, device=device, dtype=compute_dtype))
                indices.append(
                    (
                        torch.as_tensor(ref_low, device=device, dtype=torch.long),
                        torch.as_tensor(ref_high, device=device, dtype=torch.long),
                    )
                )

        return boundaries, indices, n_panels, total_evals

    @staticmethod
    def _shift_invariant_pass_1d(
        func,
        nodes_u: torch.Tensor,
        wk_u: torch.Tensor,
        wg_u: torch.Tensor,
        bounds_indices,
        scalars,
        *,
        n_gk: int,
        device: torch.device,
        dtype: torch.dtype,
        max_values: Optional[int],
    ) -> Tuple[torch.Tensor, torch.Tensor, int]:
        """Evaluate 1D cumulative $(G_n, K_{2n+1})$ panel differences."""
        n_panels = nodes_u.shape[0]
        budget = max(1, elements_budget(device, dtype) // n_gk)
        if max_values is not None:
            budget = max(1, min(budget, int(max_values)))

        def evaluate_1d(start: int, stop: int) -> Tuple[torch.Tensor, torch.Tensor]:
            vals = _broadcast_values(
                func(nodes_u[start:stop].reshape(-1), *scalars),
                ((stop - start) * n_gk,),
                device=device,
                dtype=dtype,
            ).reshape(stop - start, n_gk)
            pk = (wk_u[start:stop].to(vals.dtype) * vals).sum(dim=1)
            pg = (wg_u[start:stop].to(vals.dtype) * vals).sum(dim=1)
            return pk, torch.abs(pk - pg).to(dtype)

        pieces = _chunked_with_oom_retry(
            n_panels,
            budget,
            evaluate_1d,
            label=f"shift-invariant GK panel rule with {n_gk} nodes",
            device=device,
        )
        panels_k = torch.cat([p[0] for p in pieces])
        panels_err = torch.cat([p[1] for p in pieces])
        cum_k = torch.cat(
            [torch.zeros(1, device=device, dtype=panels_k.dtype), panels_k.cumsum(dim=0)]
        )
        cum_err = torch.cat(
            [torch.zeros(1, device=device, dtype=dtype), panels_err.cumsum(dim=0)]
        )
        lower, upper = bounds_indices
        return (
            cum_k[upper] - cum_k[lower],
            torch.abs(cum_err[upper] - cum_err[lower]),
            int(n_panels * n_gk),
        )

    @staticmethod
    def _shift_invariant_pass_2d(
        func,
        nodes: Sequence[torch.Tensor],
        wk_list: Sequence[torch.Tensor],
        wg_list: Sequence[torch.Tensor],
        indices,
        scalars,
        *,
        n_gk: int,
        device: torch.device,
        dtype: torch.dtype,
        max_values: Optional[int],
    ) -> Tuple[torch.Tensor, torch.Tensor, int]:
        """Evaluate 2D cumulative $(G_n, K_{2n+1})$ panel differences via strip chunking."""
        n_panels_u, n_panels_v = nodes[0].shape[0], nodes[1].shape[0]
        n_v = n_panels_v * n_gk
        v_nodes = nodes[1].reshape(-1)
        budget = max(1, elements_budget(device, dtype) // max(1, n_v * n_gk))
        if max_values is not None:
            budget = max(1, min(budget, int(max_values)))

        def evaluate_2d(start: int, stop: int) -> Tuple[torch.Tensor, torch.Tensor]:
            u_nodes = nodes[0][start:stop].reshape(-1)
            vals = _broadcast_values(
                func(u_nodes.unsqueeze(1), v_nodes.unsqueeze(0), *scalars),
                ((stop - start) * n_gk, n_v),
                device=device,
                dtype=dtype,
            ).reshape(stop - start, n_gk, n_v)
            sk = torch.einsum("sp,spv->sv", wk_list[0][start:stop].to(vals.dtype), vals)
            sg = torch.einsum("sp,spv->sv", wg_list[0][start:stop].to(vals.dtype), vals)
            return sk, sg

        strips = _chunked_with_oom_retry(
            n_panels_u,
            budget,
            evaluate_2d,
            label=f"shift-invariant 2D GK panel rule with {n_gk} nodes",
            device=device,
        )
        strip_k = torch.cat([s[0] for s in strips], dim=0)
        strip_g = torch.cat([s[1] for s in strips], dim=0)
        panels_k = torch.einsum(
            "tq,stq->st",
            wk_list[1].to(strip_k.dtype),
            strip_k.reshape(n_panels_u, n_panels_v, n_gk),
        )
        panels_g = torch.einsum(
            "tq,stq->st",
            wg_list[1].to(strip_g.dtype),
            strip_g.reshape(n_panels_u, n_panels_v, n_gk),
        )
        panels_err = torch.abs(panels_k - panels_g).to(dtype)

        cum_k = torch.zeros(
            (n_panels_u + 1, n_panels_v + 1), device=device, dtype=panels_k.dtype
        )
        cum_k[1:, 1:] = panels_k.cumsum(dim=0).cumsum(dim=1)

        cum_err = torch.zeros(
            (n_panels_u + 1, n_panels_v + 1), device=device, dtype=dtype
        )
        cum_err[1:, 1:] = panels_err.cumsum(dim=0).cumsum(dim=1)

        (lower_u, upper_u), (lower_v, upper_v) = indices
        val_out = (
            cum_k[upper_u, upper_v]
            - cum_k[lower_u, upper_v]
            - cum_k[upper_u, lower_v]
            + cum_k[lower_u, lower_v]
        )
        err_out = torch.clamp(
            cum_err[upper_u, upper_v]
            - cum_err[lower_u, upper_v]
            - cum_err[upper_u, lower_v]
            + cum_err[lower_u, lower_v],
            min=0.0,
        )
        return val_out, err_out, int(n_panels_u * n_panels_v * (n_gk ** 2))

    @staticmethod
    def _shift_invariant_pass(
        func,
        boundaries: Sequence[torch.Tensor],
        indices,
        scalars,
        *,
        n_gauss: int,
        device: torch.device,
        dtype: torch.dtype,
        max_values: Optional[int] = None,
    ) -> Tuple[torch.Tensor, torch.Tensor, int]:
        """Dispatch 1D or 2D cumulative $(G_n, K_{2n+1})$ panel evaluation."""
        nodes, wk_list, wg_list = [], [], []
        for boundary in boundaries:
            ax_nodes, ax_wk, ax_wg = _panel_gk_nodes_weights(boundary, n_gauss)
            nodes.append(ax_nodes)
            wk_list.append(ax_wk)
            wg_list.append(ax_wg)
        n_gk = 2 * int(n_gauss) + 1

        if len(boundaries) == 1:
            return TorchSymPy._shift_invariant_pass_1d(
                func,
                nodes[0],
                wk_list[0],
                wg_list[0],
                indices[0],
                scalars,
                n_gk=n_gk,
                device=device,
                dtype=dtype,
                max_values=max_values,
            )
        return TorchSymPy._shift_invariant_pass_2d(
            func,
            nodes,
            wk_list,
            wg_list,
            indices,
            scalars,
            n_gk=n_gk,
            device=device,
            dtype=dtype,
            max_values=max_values,
        )

    def _evaluate_shift_invariant_integral(
        self,
        integral,
        free_symbols,
        params_list,
        *,
        dtype=None,
        device=None,
        chunk_size_params=None,
        on_nonconvergence: Optional[str] = None,
        **unused_solver_kwargs,
    ) -> Optional[Tuple[torch.Tensor, IntegrationResult]]:
        """Evaluate a convolution integral via wavenumber-aware cumulative GK panels.

        Examples
        --------
        >>> import sympy as sp, torch
        >>> x0, X = sp.symbols("x0 X", real=True)
        >>> val, info = TorchSymPy()._evaluate_shift_invariant_integral(
        ...     sp.Integral(1 / (1 + (X - x0)**2), (x0, -1, 1)),
        ...     [X],
        ...     [torch.tensor([0.0], dtype=torch.float64)],
        ... )
        >>> info.strategy, info.converged, round(float(val[0]), 6)  # 2*atan(1) = pi/2
        ('shift-invariant', True, 1.570796)
        """
        if not getattr(self, "shift_invariant_integration", True):
            return None
        plan = _shift_invariant_plan(integral, free_symbols)
        if plan is None:
            return None

        policy = self.on_nonconvergence if on_nonconvergence is None else on_nonconvergence
        max_values = _explicit_chunk_size(chunk_size_params)
        device, compute_dtype, _ = _resolve_refined_device_dtype(device, dtype)

        prepared = _prepare_real_param_batch(
            free_symbols, params_list, device=device, dtype=compute_dtype
        )
        if prepared is None:
            return None
        tensors, batch_shape, n_values, flat = prepared
        if any(axis.parameter not in tensors for axis in plan.axes):
            return None

        coordinates = [axis.coordinate for axis in plan.axes]
        extra = sorted(
            plan.kernel.free_symbols - set(coordinates), key=lambda sym: sym.name
        )
        scalars = []
        for sym in extra:
            if sym not in flat:
                return None
            unique = torch.unique(flat[sym])
            if unique.numel() != 1:
                return None
            scalars.append(unique.reshape(()))

        func = self._lambdify(
            tuple(coordinates + extra),
            plan.kernel,
            self._default_modules(),
            cacheable=True,
        )
        panel_setup = self._build_shift_invariant_panels(
            plan,
            func,
            flat,
            scalars,
            n_values,
            device=device,
            compute_dtype=compute_dtype,
        )
        if panel_setup is None:
            return None
        boundaries, indices, n_panels, total_evals = panel_setup

        max_gauss = max(2, int(self.shift_invariant_max_nodes) // 2)
        n_gauss = min(max_gauss, max(2, int(self.shift_invariant_start_nodes) // 2))
        tol = _noise_limited_tol(self.shift_invariant_tol, compute_dtype)
        eps_mach = float(torch.finfo(compute_dtype).eps)

        previous: Optional[torch.Tensor] = None
        previous_rel: Optional[float] = None
        stalled = 0
        status = "converged"
        converged = True

        while True:
            value, gk_err, pass_evals = self._shift_invariant_pass(
                func,
                boundaries,
                indices,
                scalars,
                n_gauss=n_gauss,
                device=device,
                dtype=compute_dtype,
                max_values=max_values,
            )
            total_evals += pass_evals
            disc_err = (
                torch.maximum(gk_err, torch.abs(value - previous).to(compute_dtype))
                if previous is not None
                else gk_err
            )
            scale = torch.clamp(torch.max(torch.abs(value)), min=1e-300)
            confirmed = previous is not None or bool(
                torch.max(disc_err) <= 0.01 * tol * scale
            )
            if confirmed and bool(torch.max(disc_err) <= tol * scale):
                status, converged = "converged", True
                break

            relative = float(torch.max(disc_err).item()) / float(scale.item())
            if _is_precision_stalled(relative, previous_rel, eps_mach):
                stalled += 1
                if stalled >= 2:
                    status, converged = "precision_stalled", False
                    _handle_nonconvergence(
                        policy,
                        f"Shift-invariant quadrature reached precision floor at "
                        f"{2 * n_gauss + 1} Kronrod nodes/panel (relative error "
                        f"{relative:.2e} > tolerance {tol:.2e}); use dtype=torch.float64.",
                    )
                    break
            else:
                stalled = 0
            previous_rel = relative

            if n_gauss >= max_gauss:
                status, converged = "max_nodes_reached", False
                _handle_nonconvergence(
                    policy,
                    f"Shift-invariant quadrature did not converge within "
                    f"shift_invariant_max_nodes ({2 * n_gauss + 1} Kronrod nodes/panel "
                    f"on {n_panels} panels; estimated relative error {relative:.2e}, "
                    f"tolerance {tol:.2e}).",
                )
                break

            previous = value
            n_gauss = min(max_gauss, n_gauss * 2)

        out = value.reshape(batch_shape) if batch_shape else value.reshape(())
        err_out = disc_err.reshape(batch_shape) if batch_shape else disc_err.reshape(())
        re_t, im_t = _split_real_imag(out, dtype=compute_dtype)

        info = IntegrationResult(
            real=re_t,
            imag=im_t,
            error_estimate=err_out,
            quadrature_error=err_out,
            truncation_error=None,
            converged=converged,
            status=status,
            n_nodes=int(2 * n_gauss + 1),
            n_evaluations=int(total_evals),
            strategy="shift-invariant",
            details={"n_panels": int(n_panels), "n_gauss": int(n_gauss)},
        )
        return out, info

    # ------------------------------------------------------------------
    # Fast Path 3: Oscillatory infinite-domain half-period GK + CVZ
    # ------------------------------------------------------------------
    @staticmethod
    def _evaluate_cvz_prefix(
        env_func: Callable,
        lower_val: float,
        x_tail: torch.Tensor,
        omega_vec: torch.Tensor,
        phase0_vec: torch.Tensor,
        param_bcast: Sequence[torch.Tensor],
        trig_kind: str,
        nodes_t: torch.Tensor,
        wk_t: torch.Tensor,
        wg_t: torch.Tensor,
        *,
        device: torch.device,
        dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, torch.Tensor, int]:
        """Integrate the near-origin prefix ``[lower_val, x_tail]`` across 8 $G_{15}$–$K_{31}$ panels."""
        n_batch = int(omega_vec.numel())
        n_gk = int(nodes_t.numel())
        n_prefix_panels = 8

        p_frac = torch.linspace(0.0, 1.0, n_prefix_panels + 1, device=device, dtype=dtype)
        span_pref = (x_tail - lower_val).unsqueeze(1)
        b_low = lower_val + span_pref * p_frac[:-1].unsqueeze(0)
        b_high = lower_val + span_pref * p_frac[1:].unsqueeze(0)
        p_mid = 0.5 * (b_low + b_high)
        p_half = 0.5 * (b_high - b_low)

        x_pref = p_mid.unsqueeze(-1) + p_half.unsqueeze(-1) * nodes_t.view(1, 1, n_gk)
        flat_x = x_pref.reshape(n_batch, n_prefix_panels * n_gk)

        env_pref = _broadcast_values(
            env_func(flat_x, *param_bcast), flat_x.shape, device=device, dtype=dtype
        )
        arg_pref = omega_vec.unsqueeze(1) * flat_x + phase0_vec.unsqueeze(1)
        trig_pref = torch.sin(arg_pref) if trig_kind == "sin" else torch.cos(arg_pref)
        f_pref = (env_pref * trig_pref).reshape(n_batch, n_prefix_panels, n_gk)

        pref_k = (p_half * torch.einsum("k,bpk->bp", wk_t, f_pref)).sum(dim=1)
        pref_g = (p_half * torch.einsum("k,bpk->bp", wg_t, f_pref)).sum(dim=1)
        pref_err = torch.abs(pref_k - pref_g).to(dtype)
        return pref_k, pref_err, int(n_batch * n_prefix_panels * n_gk)

    def _evaluate_semi_infinite_cvz_ray(
        self,
        env_func: Callable,
        lower_val: float,
        omega_vec: torch.Tensor,
        phase0_vec: torch.Tensor,
        param_cols: Sequence[torch.Tensor],
        trig_kind: str,
        *,
        device: torch.device,
        dtype: torch.dtype,
        tol: float,
        policy: str,
    ) -> Tuple[torch.Tensor, torch.Tensor, bool, str, int, int]:
        """Evaluate ``Int_{lower_val}^{oo} env(x) * trig(omega*x + phase0) dx`` via CVZ."""
        if trig_kind == "exp_i":
            cos_val, cos_err, cos_conv, cos_stat, cos_nodes, cos_evals = (
                self._evaluate_semi_infinite_cvz_ray(
                    env_func,
                    lower_val,
                    omega_vec,
                    phase0_vec,
                    param_cols,
                    "cos",
                    device=device,
                    dtype=dtype,
                    tol=tol,
                    policy=policy,
                )
            )
            sin_val, sin_err, sin_conv, sin_stat, sin_nodes, sin_evals = (
                self._evaluate_semi_infinite_cvz_ray(
                    env_func,
                    lower_val,
                    omega_vec,
                    phase0_vec,
                    param_cols,
                    "sin",
                    device=device,
                    dtype=dtype,
                    tol=tol,
                    policy=policy,
                )
            )
            return (
                cos_val + 1j * sin_val,
                torch.sqrt(cos_err ** 2 + sin_err ** 2),
                cos_conv and sin_conv,
                cos_stat if not cos_conv else sin_stat,
                max(cos_nodes, sin_nodes),
                cos_evals + sin_evals,
            )

        n_batch = int(omega_vec.numel())
        n_gauss = OSCILLATORY_INF_GK_GAUSS
        n_gk = 2 * n_gauss + 1
        ref_nodes, ref_wk, ref_wg = _gauss_kronrod_nodes_weights(n_gauss)
        nodes_t = torch.as_tensor(ref_nodes, device=device, dtype=dtype)
        wk_t = torch.as_tensor(ref_wk, device=device, dtype=dtype)
        wg_t = torch.as_tensor(ref_wg, device=device, dtype=dtype)

        abs_omega = torch.abs(omega_vec)
        sign_omega = torch.where(
            omega_vec >= 0, torch.ones_like(omega_vec), -torch.ones_like(omega_vec)
        )
        eff_phase = sign_omega * phase0_vec
        zero_shift = 0.0 if trig_kind == "sin" else 0.5 * math.pi

        h_step = math.pi / abs_omega
        min_tail = lower_val + 4.0 * h_step
        m_idx = torch.ceil((abs_omega * min_tail + eff_phase - zero_shift) / math.pi)
        x_tail = (m_idx * math.pi + zero_shift - eff_phase) / abs_omega

        param_bcast = [col.unsqueeze(1) for col in param_cols]
        pref_k, pref_err, total_evals = self._evaluate_cvz_prefix(
            env_func,
            lower_val,
            x_tail,
            omega_vec,
            phase0_vec,
            param_bcast,
            trig_kind,
            nodes_t,
            wk_t,
            wg_t,
            device=device,
            dtype=dtype,
        )

        max_p = max(12, int(self.oscillatory_max_panels))
        m_panels = min(max_p, max(12, OSCILLATORY_INF_START_PANELS))
        converged = True
        status = "converged"
        h_col = h_step.unsqueeze(1)
        half_h = 0.5 * h_col

        while True:
            j_idx = torch.arange(m_panels, device=device, dtype=dtype).unsqueeze(0)
            lows = x_tail.unsqueeze(1) + j_idx * h_col
            mids = lows + 0.5 * h_col
            x_pts = mids.unsqueeze(-1) + half_h.unsqueeze(-1) * nodes_t.view(1, 1, n_gk)
            flat_x = x_pts.reshape(n_batch, m_panels * n_gk)

            env_vals = _broadcast_values(
                env_func(flat_x, *param_bcast), flat_x.shape, device=device, dtype=dtype
            )
            arg_vals = omega_vec.unsqueeze(1) * flat_x + phase0_vec.unsqueeze(1)
            trig_vals = torch.sin(arg_vals) if trig_kind == "sin" else torch.cos(arg_vals)
            f_vals = (env_vals * trig_vals).reshape(n_batch, m_panels, n_gk)
            total_evals += int(n_batch * m_panels * n_gk)

            u_k = half_h * torch.einsum("k,bmk->bm", wk_t, f_vals)
            u_g = half_h * torch.einsum("k,bmk->bm", wg_t, f_vals)
            panel_gk_err = torch.abs(u_k - u_g).sum(dim=1).to(dtype)

            w_full = torch.as_tensor(_cvz_weights(m_panels), device=device, dtype=u_k.dtype)
            w_prev = torch.as_tensor(
                _cvz_weights(m_panels - 4), device=device, dtype=u_k.dtype
            )
            tail_full = (u_k * w_full.unsqueeze(0)).sum(dim=1)
            tail_prev = (u_k[:, :-4] * w_prev.unsqueeze(0)).sum(dim=1)
            cvz_err = torch.abs(tail_full - tail_prev).to(dtype)

            est_val = pref_k + tail_full
            est_err = pref_err + panel_gk_err + cvz_err
            atol_floor = max(1e-13, 64.0 * float(torch.finfo(dtype).eps))
            target_bound = atol_floor + tol * torch.abs(est_val).to(dtype)

            if bool(torch.all(est_err <= target_bound)):
                converged, status = True, "converged"
                break

            if m_panels >= max_p:
                converged, status = False, "max_nodes_reached"
                max_ratio = float(torch.max(est_err / target_bound).item())
                _handle_nonconvergence(
                    policy,
                    f"Oscillatory infinite-tail CVZ quadrature reached "
                    f"oscillatory_max_panels={m_panels} with error/tolerance "
                    f"ratio {max_ratio:.2e} (tol={tol:.2e}).",
                )
                break

            m_panels = min(max_p, m_panels + 16)

        return est_val, est_err, converged, status, int((8 + m_panels) * n_gk), total_evals

    def _evaluate_oscillatory_infinite_integral(
        self,
        integral: Integral,
        free_symbols: Sequence[Symbol],
        params_list: Sequence[Any],
        *,
        dtype=None,
        device=None,
        on_nonconvergence: Optional[str] = None,
        **unused_solver_kwargs,
    ) -> Optional[Tuple[torch.Tensor, IntegrationResult]]:
        """Evaluate 1D infinite/semi-infinite harmonic integrals via CVZ tail acceleration.

        Examples
        --------
        >>> import sympy as sp
        >>> x = sp.Symbol("x", real=True)
        >>> val, info = TorchSymPy()._evaluate_oscillatory_infinite_integral(
        ...     sp.Integral(sp.sin(x) / (x**2 + 1), (x, 0, sp.oo)), [], []
        ... )
        >>> info.strategy, info.converged, round(float(val), 6)
        ('oscillatory-cvz', True, 0.646761)
        """
        if not getattr(self, "oscillatory_integration", True):
            return None
        plan = _oscillatory_infinite_plan(integral)
        if plan is None:
            return None

        policy = self.on_nonconvergence if on_nonconvergence is None else on_nonconvergence
        device, compute_dtype, _ = _resolve_refined_device_dtype(device, dtype)
        tol = _noise_limited_tol(self.oscillatory_tol, compute_dtype)

        prepared = _prepare_real_param_batch(
            free_symbols, params_list, device=device, dtype=compute_dtype
        )
        if prepared is None:
            return None
        tensors, batch_shape, n_values, flat = prepared

        needed = (
            plan.envelope.free_symbols | plan.omega.free_symbols | plan.phase0.free_symbols
        ) - {plan.variable}
        if any(sym not in tensors for sym in needed):
            return None

        def compile_cached(expression, arguments):
            return self._lambdify(
                tuple(arguments), expression, self._default_modules(), cacheable=True
            )

        omega_syms = sorted(plan.omega.free_symbols, key=lambda s: s.name)
        omega_raw = (
            compile_cached(plan.omega, omega_syms)(*[flat[s] for s in omega_syms])
            if omega_syms
            else float(plan.omega)
        )
        omega_vec = torch.broadcast_to(
            _as_float_tensor(omega_raw).to(device=device, dtype=compute_dtype), (n_values,)
        ).clone()

        osc_mask = torch.abs(omega_vec) >= 0.25
        if not bool(torch.any(osc_mask)):
            return None

        phase_syms = sorted(plan.phase0.free_symbols, key=lambda s: s.name)
        phase_raw = (
            compile_cached(plan.phase0, phase_syms)(*[flat[s] for s in phase_syms])
            if phase_syms
            else float(plan.phase0)
        )
        phase_vec = torch.broadcast_to(
            _as_float_tensor(phase_raw).to(device=device, dtype=compute_dtype), (n_values,)
        ).clone()

        env_syms = sorted(plan.envelope.free_symbols - {plan.variable}, key=lambda s: s.name)

        def eval_ray(lower_bound: float, sign_x: float, mask: torch.Tensor):
            sub_env = (
                plan.envelope
                if sign_x > 0
                else plan.envelope.subs(plan.variable, -plan.variable)
            )
            env_fn = compile_cached(sub_env, (plan.variable, *env_syms))
            return self._evaluate_semi_infinite_cvz_ray(
                env_fn,
                lower_bound,
                sign_x * omega_vec[mask],
                phase_vec[mask],
                [flat[s][mask] for s in env_syms],
                plan.kind,
                device=device,
                dtype=compute_dtype,
                tol=tol,
                policy=policy,
            )

        out_dtype = _complex_dtype(compute_dtype) if plan.kind == "exp_i" else compute_dtype
        full_val = torch.zeros(n_values, device=device, dtype=out_dtype)
        full_err = torch.zeros(n_values, device=device, dtype=compute_dtype)

        if plan.lower == -oo and plan.upper == oo:
            v_pos, e_pos, c_pos, s_pos, nn_pos, ev_pos = eval_ray(0.0, 1.0, osc_mask)
            v_neg, e_neg, c_neg, s_neg, nn_neg, ev_neg = eval_ray(0.0, -1.0, osc_mask)
            osc_val, osc_err = v_pos + v_neg, e_pos + e_neg
            all_conv = c_pos and c_neg
            worst_status = s_pos if not c_pos else s_neg
            max_nodes, total_evals = nn_pos + nn_neg, ev_pos + ev_neg
        elif plan.upper == oo:
            osc_val, osc_err, all_conv, worst_status, max_nodes, total_evals = eval_ray(
                float(plan.lower), 1.0, osc_mask
            )
        elif plan.lower == -oo:
            osc_val, osc_err, all_conv, worst_status, max_nodes, total_evals = eval_ray(
                -float(plan.upper), -1.0, osc_mask
            )
        else:
            return None

        full_val[osc_mask] = osc_val.to(out_dtype)
        full_err[osc_mask] = osc_err

        # Low-frequency batch entries (|omega| < 0.25) fall back to double-exponential GK
        if not bool(torch.all(osc_mask)):
            low_mask = ~osc_mask
            texpr_low = self.torchify(
                integral,
                params=list(free_symbols),
                change_of_variables_method="double-exponential",
            )
            low_params = (
                torch.stack([flat[s][low_mask] for s in free_symbols], dim=-1)
                if free_symbols
                else None
            )
            low_res = texpr_low.integrate_adaptive(
                params_values=low_params,
                rtol=tol,
                device=device,
                dtype=compute_dtype,
                on_nonconvergence=policy,
            )
            full_val[low_mask] = low_res.value.reshape(-1).to(out_dtype)
            full_err[low_mask] = low_res.error_estimate.reshape(-1)
            total_evals += low_res.n_evaluations
            max_nodes = max(max_nodes, low_res.n_nodes)
            if not low_res.converged:
                all_conv, worst_status = False, low_res.status

        full_val = _apply_projection(full_val, plan.outer)
        shaped_val = full_val.reshape(batch_shape) if batch_shape else full_val.reshape(())
        shaped_err = full_err.reshape(batch_shape) if batch_shape else full_err.reshape(())
        re_t, im_t = _split_real_imag(shaped_val, dtype=compute_dtype)

        info = IntegrationResult(
            real=re_t,
            imag=im_t,
            error_estimate=shaped_err,
            quadrature_error=shaped_err,
            truncation_error=torch.zeros_like(shaped_err),
            converged=all_conv,
            status=worst_status,
            n_nodes=max_nodes,
            n_evaluations=total_evals,
            strategy="oscillatory-cvz",
        )
        return shaped_val, info

    # ------------------------------------------------------------------
    # Composite expression evaluation (`eval_numeric`)
    # ------------------------------------------------------------------
    def _solve_single_integral(
        self,
        integral_node: Integral,
        free_symbols: Sequence[Symbol],
        params_list: Sequence[Any],
        params_values: Any,
        *,
        solver: str,
        change_of_variables_method: str,
        cov_eps: Union[float, str],
        smart: bool,
        policy: str,
        solver_kwargs: Dict[str, Any],
    ) -> Tuple[torch.Tensor, IntegrationResult]:
        """Evaluate one ``Integral`` node via fast paths or fallback ``solver``."""
        if smart:
            for fast_path in (
                self._evaluate_separable_integral,
                self._evaluate_shift_invariant_integral,
                self._evaluate_oscillatory_infinite_integral,
            ):
                fast_out = fast_path(
                    integral_node,
                    free_symbols,
                    params_list,
                    on_nonconvergence=policy,
                    **solver_kwargs,
                )
                if fast_out is not None:
                    return fast_out

        texpr = self.torchify(
            integral_node,
            params=free_symbols,
            change_of_variables_method=change_of_variables_method,
            cov_eps=cov_eps,
        )

        if solver == "adaptive":
            allowed = {
                "rtol",
                "atol",
                "n_gauss",
                "start_panels",
                "max_panels",
                "chunk_size_params",
                "device",
                "dtype",
            }
            adaptive_kw = {k: v for k, v in solver_kwargs.items() if k in allowed}
            info = texpr.integrate_adaptive(
                params_values=params_values, on_nonconvergence=policy, **adaptive_kw
            )
            return info.value, info

        if solver == "batched":
            info = texpr.torch_integrate_batched(
                params_values=params_values, return_info=True, **solver_kwargs
            )
            return info.value, info

        re_part, im_part = texpr.torchquad_integrate_vectorized(
            params_values=params_values, **solver_kwargs
        )
        trunc_err, _ = texpr.estimate_truncation_error(params_values=params_values)
        nan_err = torch.full_like(re_part, float("nan"))
        n_axis = int(solver_kwargs.get("N", 21))
        info = IntegrationResult(
            real=re_part,
            imag=im_part,
            error_estimate=trunc_err if trunc_err is not None else nan_err,
            quadrature_error=nan_err,
            truncation_error=trunc_err,
            converged=True,
            status="fixed_grid",
            n_nodes=n_axis,
            n_evaluations=(n_axis ** max(texpr.dim, 1)) * max(1, int(re_part.numel())),
            strategy="vectorized",
        )
        return info.value, info

    @staticmethod
    def _aggregate_child_results(
        re_final: torch.Tensor,
        im_final: torch.Tensor,
        child_results: Sequence[IntegrationResult],
    ) -> IntegrationResult:
        """Combine per-integral ``IntegrationResult`` records for a composite expression."""
        if not child_results:
            zeros = torch.zeros_like(re_final)
            return IntegrationResult(
                real=re_final,
                imag=im_final,
                error_estimate=zeros,
                quadrature_error=zeros,
                truncation_error=None,
                converged=True,
                status="converged",
                n_nodes=0,
                n_evaluations=0,
                strategy="algebraic",
            )

        all_conv = all(r.converged for r in child_results)
        failed_statuses = [r.status for r in child_results if not r.converged]
        agg_status = failed_statuses[0] if failed_statuses else child_results[0].status
        strategies = sorted({r.strategy for r in child_results})
        agg_strategy = strategies[0] if len(strategies) == 1 else "composite"

        q_err = torch.zeros_like(re_final)
        t_err: Optional[torch.Tensor] = None
        for res in child_results:
            q_err = q_err + torch.broadcast_to(
                res.quadrature_error.to(re_final.device, re_final.dtype), re_final.shape
            )
            if res.truncation_error is not None:
                rt = torch.broadcast_to(
                    res.truncation_error.to(re_final.device, re_final.dtype), re_final.shape
                )
                t_err = rt if t_err is None else t_err + rt

        return IntegrationResult(
            real=re_final,
            imag=im_final,
            error_estimate=q_err + t_err if t_err is not None else q_err,
            quadrature_error=q_err,
            truncation_error=t_err,
            converged=all_conv,
            status=agg_status,
            n_nodes=max(r.n_nodes for r in child_results),
            n_evaluations=sum(r.n_evaluations for r in child_results),
            strategy=agg_strategy,
            details={"children": list(child_results)},
        )

    @staticmethod
    def _reraise_if_out_of_memory(
        exc: BaseException,
        integral_node: Integral,
        params_list: Sequence[Any],
        solver: str,
        solver_kwargs: Dict[str, Any],
    ) -> None:
        """Convert allocator exceptions into an actionable ``MemoryError``."""
        if not _is_out_of_memory_error(exc):
            return
        n_values = max(
            (
                int(np.prod(np.shape(p)))
                for p in params_list
                if torch.is_tensor(p) or isinstance(p, np.ndarray)
            ),
            default=1,
        )
        raise MemoryError(
            f"Ran out of memory while integrating {integral_node} for "
            f"~{n_values} parameter values with solver='{solver}' "
            f"({solver_kwargs}). Fixes: pass dtype=torch.float64, lower N, "
            f"pass chunk_size_params=<e.g. 4096>, or use a coarser mesh."
        ) from exc

    def eval_numeric(
        self,
        expr,
        params_values=None,
        solver: str = "batched",
        change_of_variables_method: str = "tangent",
        cov_eps: Union[float, str] = 1e-7,
        smart: bool = True,
        return_info: bool = False,
        on_nonconvergence: Optional[str] = None,
        **solver_kwargs,
    ):
        """Evaluate a composite SymPy expression or equation containing ``Integral`` terms.

        When ``smart=True``, attempts separable 1D Gauss–Kronrod, shift-invariant
        cumulative convolution, and oscillatory infinite-tail CVZ fast paths before
        falling back to ``solver`` (``"batched"``, ``"vectorized"``, or ``"adaptive"``).

        Examples
        --------
        1. Scalar oscillatory infinite integral (modified Bessel ``K_0(1)`` via CVZ):

        >>> import sympy as sp, torch
        >>> from torchsympy import TorchSymPy
        >>> x, p = sp.symbols("x p", real=True)
        >>> lt = TorchSymPy()
        >>> k0 = lt.eval_numeric(sp.Integral(sp.cos(x) / sp.sqrt(x**2 + 1), (x, 0, sp.oo)))
        >>> round(float(k0), 10)
        0.4210244382

        2. Batched parameter sweep ``int_0^oo exp(-x) * cos(p * x) dx = 1 / (1 + p^2)``:

        >>> p_grid = torch.tensor([0.0, 1.0, 2.0], dtype=torch.float64)
        >>> re, im = lt.eval_numeric(
        ...     sp.Integral(sp.exp(-x) * sp.cos(p * x), (x, 0, sp.oo)),
        ...     params_values=p_grid,
        ...     solver="adaptive",
        ...     change_of_variables_method="double-exponential",
        ... )
        >>> [round(v, 6) for v in re.tolist()]
        [1.0, 0.5, 0.2]

        3. Composite expression combining multiple integrals with ``return_info=True``:

        >>> y = sp.Symbol("y", real=True)
        >>> comp = (
        ...     sp.Integral(sp.sin(p * (x**2 + y**2)), (x, -1, 1), (y, -1, 1)) ** 2
        ...     + sp.Integral(sp.cos(p * (x**2 + y**2)), (x, -1, 1), (y, -1, 1)) ** 2
        ... )
        >>> res = lt.eval_numeric(
        ...     comp, params_values=torch.tensor([5.0, 10.0], dtype=torch.float64), return_info=True
        ... )
        >>> res.converged, res.strategy, len(res.real)
        (True, 'separable', 2)
        """
        if solver not in ("batched", "vectorized", "adaptive"):
            raise ValueError(
                f"Unknown solver '{solver}'. Expected 'batched', 'vectorized', or 'adaptive'."
            )

        policy = self.on_nonconvergence if on_nonconvergence is None else on_nonconvergence
        if isinstance(expr, Eq):
            expr = expr.rhs

        free_symbols = sorted(expr.free_symbols, key=lambda sym: sym.name)
        params_list = self._split_params_for_lambdify(params_values, len(free_symbols))
        is_batched = any(
            (torch.is_tensor(p) and p.ndim > 0) or (isinstance(p, np.ndarray) and p.ndim > 0)
            for p in params_list
        )
        child_results: List[IntegrationResult] = []

        def eval_node(integral_node: Integral) -> torch.Tensor:
            try:
                val, info = self._solve_single_integral(
                    integral_node,
                    free_symbols,
                    params_list,
                    params_values,
                    solver=solver,
                    change_of_variables_method=change_of_variables_method,
                    cov_eps=cov_eps,
                    smart=smart,
                    policy=policy,
                    solver_kwargs=solver_kwargs,
                )
            except (IndexError, RuntimeError, MemoryError) as exc:
                self._reraise_if_out_of_memory(
                    exc, integral_node, params_list, solver, solver_kwargs
                )
                raise
            child_results.append(info)
            return val

        # Scalar parameter path: return a SymPy Float (or complex SymPy expression)
        if not is_batched:
            def walk_scalar(node):
                if isinstance(node, Integral):
                    if node.function.is_zero is True or node.function == 0:
                        return SympyFloat(0.0)
                    val = eval_node(node)
                    if torch.is_tensor(val):
                        if val.numel() != 1:
                            raise RuntimeError(
                                f"Expected a scalar result for {node}; got shape {tuple(val.shape)}"
                            )
                        val = val.item()
                    if isinstance(val, complex):
                        if abs(val.imag) < 1e-12:
                            return SympyFloat(val.real)
                        return SympyFloat(val.real) + sympy_I * SympyFloat(val.imag)
                    return SympyFloat(val)
                return node if not node.args else node.func(*[walk_scalar(a) for a in node.args])

            scalar_out = walk_scalar(expr)
            c_val = complex(scalar_out)
            self.last_result = self._aggregate_child_results(
                torch.tensor(c_val.real, dtype=torch.float64),
                torch.tensor(c_val.imag, dtype=torch.float64),
                child_results,
            )
            return self.last_result if return_info else scalar_out

        # Batched parameter path: substitute dummy symbols for evaluated Integral tensors
        dummy_map: Dict[Symbol, Any] = {}

        def walk_batched(node):
            if isinstance(node, Integral):
                if node.function.is_zero is True or node.function == 0:
                    return SympyFloat(0.0)
                dummy = Symbol(f"_en_{len(dummy_map)}")
                dummy_map[dummy] = eval_node(node)
                return dummy
            return node if not node.args else node.func(*[walk_batched(a) for a in node.args])

        expr_with_dummies = walk_batched(expr)
        ref_device = next(
            (v.device for v in dummy_map.values() if torch.is_tensor(v)),
            next((p.device for p in params_list if torch.is_tensor(p)), torch.device("cpu")),
        )
        args_symbols = free_symbols + list(dummy_map)
        args_values = [torch.as_tensor(p, device=ref_device) for p in params_list] + [
            v.to(device=ref_device) if torch.is_tensor(v) else torch.as_tensor(v, device=ref_device)
            for v in dummy_map.values()
        ]

        outer_func = self._lambdify(
            tuple(args_symbols), expr_with_dummies, self._default_modules(), cacheable=True
        )
        result = outer_func(*args_values)

        if torch.is_tensor(result):
            re_final, im_final = _split_real_imag(result)
            self.last_result = self._aggregate_child_results(
                re_final, im_final, child_results
            )
            return self.last_result if return_info else (re_final, im_final)

        if isinstance(result, complex):
            re_s, im_s = SympyFloat(result.real), SympyFloat(result.imag)
            re_t = torch.tensor(result.real, dtype=torch.float64)
            im_t = torch.tensor(result.imag, dtype=torch.float64)
        else:
            re_s, im_s = SympyFloat(result), SympyFloat(0.0)
            re_t = torch.tensor(float(result), dtype=torch.float64)
            im_t = torch.tensor(0.0, dtype=torch.float64)

        self.last_result = self._aggregate_child_results(re_t, im_t, child_results)
        return self.last_result if return_info else (re_s, im_s)
