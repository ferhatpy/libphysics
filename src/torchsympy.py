# -*- coding: utf-8 -*-
"""Symbolic-to-tensor numerical integration and differentiation in PyTorch.

Compiles symbolic SymPy integrals and expressions into cached PyTorch callables
(``TorchExpr``) supporting batched fixed-grid quadrature, embedded and adaptive
Gauss-Kronrod error control, endpoint truncation diagnostics, reverse-mode
automatic differentiation, and structure-exploiting oscillatory solvers
(separable, shift-invariant convolution, and Cohen-Villegas-Zagier tail
extrapolation).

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
from decimal import Decimal, localcontext
from functools import lru_cache
from itertools import permutations, product
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import torch
from loguru import logger
from scipy import linalg as scipy_linalg, special as scipy_special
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
    Symbol,
    atanh,
    conjugate as sympy_conjugate,
    cos as sympy_cos,
    cosh as sympy_cosh,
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
    tanh as sympy_tanh,
)

__all__ = [
    "ConvergenceError",
    "ConvergenceReport",
    "IntegrationConvergenceWarning",
    "IntegrationResult",
    "IntegrationWarning",
    "MAX_ELEMENTS_PER_EVALUATION",
    "MEMORY_FRACTION_PER_EVALUATION",
    "TEMPORARIES_PER_EVALUATION",
    "TorchExpr",
    "TorchSymPy",
    "TruncationWarning",
    "clear_caches",
    "elements_budget",
    "setup_logging",
]

QuadratureRule = Callable[..., Tuple[torch.Tensor, torch.Tensor]]


# ============================================================================
# 1. Public Types, Exceptions, Warnings & Logging
# ============================================================================
class IntegrationConvergenceWarning(UserWarning):
    """Warning emitted when numerical quadrature fails to reach target convergence."""


IntegrationWarning = IntegrationConvergenceWarning


class TruncationWarning(IntegrationConvergenceWarning):
    """Warning emitted when endpoint-inset truncation dominates requested tolerance."""


class ConvergenceError(RuntimeError):
    """Raised when numerical quadrature fails and on_nonconvergence='raise'."""


@dataclass
class ConvergenceReport:
    """Diagnostic record for a numerical quadrature evaluation."""

    converged: bool
    status: str
    error_estimate: float
    rel_error_estimate: float
    n_nodes: int
    method: str
    truncation_estimate: Optional[float] = None
    error_tensor: Optional[torch.Tensor] = None
    n_evaluations: int = 0
    strategy: Optional[str] = None


@dataclass
class IntegrationResult:
    """Structured result and diagnostic metadata for an integration call.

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
    ...     change_of_variables_method="tanh-sinh",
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
        """Complex tensor when imag has non-zero entries, otherwise real.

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
        """Return (real, imag) matching the standard tuple API.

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


def _normalize_policy(
    on_nonconvergence: Optional[str] = None,
    *,
    strict: Optional[bool] = None,
    warn: Optional[bool] = None,
) -> str:
    if strict:
        return "raise"
    if on_nonconvergence is not None:
        norm = str(on_nonconvergence).strip().lower()
        if norm not in ("warn", "raise", "ignore"):
            raise ValueError(
                f"on_nonconvergence must be 'warn', 'raise', or 'ignore'; got {on_nonconvergence!r}"
            )
        return norm
    if warn is False:
        return "ignore"
    return "warn"


def _handle_nonconvergence(
    policy: Optional[str],
    message: str,
    *,
    warning_cls=IntegrationConvergenceWarning,
    stacklevel: int = 3,
) -> None:
    """Emit a visible Python warning or raise according to policy
    Examples
    --------
    >>> _handle_nonconvergence("ignore", "not converged")
    >>> try:
    ...     _handle_nonconvergence("raise", "strict failure")
    ... except ConvergenceError as exc:
    ...     print(type(exc).__name__)
    ConvergenceError
    """
    norm = _normalize_policy(policy)
    logger.warning(message)
    if norm == "raise":
        raise ConvergenceError(message)
    if norm == "warn":
        warnings.warn(message, warning_cls, stacklevel=stacklevel)


def _emit_convergence_warning(
    message: str,
    *,
    strict: bool = False,
    warn: bool = True,
    on_nonconvergence: Optional[str] = None,
    warning_cls=IntegrationConvergenceWarning,
) -> None:
    policy = _normalize_policy(on_nonconvergence, strict=strict, warn=warn)
    _handle_nonconvergence(policy, message, warning_cls=warning_cls, stacklevel=4)


_LOG_HANDLER_ID: Optional[int] = None


def setup_logging(enable: bool = False, level: str = "INFO", *, sink=None) -> None:
    """Enable or disable loguru messages emitted by this module without altering global warnings.

    Examples
    --------
    >>> import sys
    >>> setup_logging(enable=True, level="WARNING", sink=sys.stderr)
    >>> setup_logging(enable=False)  # silence module logs again
    """
    global _LOG_HANDLER_ID

    # manage torchquad debug/info logs without mutating python warnings
    try:
        import torchquad
        from loguru import logger as _tq_logger
        if not enable:
            _tq_logger.disable("torchquad")
        else:
            _tq_logger.enable("torchquad")
            if hasattr(torchquad, "set_log_level"):
                torchquad.set_log_level(level)
    except (ImportError, AttributeError):
        pass

    if _LOG_HANDLER_ID is not None:
        try:
            logger.remove(_LOG_HANDLER_ID)
        except ValueError:  # pragma: no cover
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

_GRID_CACHE: "OrderedDict[Any, Tuple[int, Callable]]" = OrderedDict()
_GRID_CACHE_MAXSIZE = 4
_GRID_CACHE_MAX_ELEMENTS = 1 << 23
#: Ceiling on ``n_quadrature_points * n_parameter_values`` per evaluation (~1 GiB in float64).
MAX_ELEMENTS_PER_EVALUATION = 1 << 27
#: Fraction of currently free device memory allowed for a single evaluation chunk.
MEMORY_FRACTION_PER_EVALUATION = 0.2
TEMPORARIES_PER_EVALUATION = 8


def _real_dtype(dtype: Optional[torch.dtype]) -> Optional[torch.dtype]:
    """Return the real counterpart of dtype (identity for real dtypes).

    Examples
    --------
    >>> _real_dtype(torch.complex128)
    torch.float64
    >>> _real_dtype(torch.float64)
    torch.float64
    """
    return _REAL_OF_COMPLEX.get(dtype, dtype)


def _complex_dtype(dtype: Optional[torch.dtype]) -> Optional[torch.dtype]:
    """Return the complex counterpart of dtype (identity for complex dtypes).

    Examples
    --------
    >>> _complex_dtype(torch.float64)
    torch.complex128
    """
    if dtype is None:
        return None
    return _COMPLEX_OF_REAL.get(dtype, dtype)


def _as_float_tensor(x: Any) -> torch.Tensor:
    """Convert x to a floating or complex tensor without float32 demotion."""
    if torch.is_tensor(x):
        if x.is_floating_point() or torch.is_complex(x):
            return x
        return x.to(torch.float64)
    if isinstance(x, complex):
        return torch.tensor(x, dtype=torch.complex128)
    if isinstance(x, (int, float)) and not isinstance(x, bool):
        return torch.tensor(float(x), dtype=torch.float64)
    tensor = torch.as_tensor(x)
    if tensor.is_floating_point() or tensor.is_complex(tensor):
        return tensor
    return tensor.to(torch.float64)


def _broadcast_values(values: Any, shape: Tuple[int, ...], *, device, dtype) -> torch.Tensor:
    """Convert an integrand return value to a tensor broadcast to shape."""
    if not torch.is_tensor(values):
        values = torch.as_tensor(values, device=device, dtype=dtype)
    return torch.broadcast_to(values, shape)


def _split_real_imag(tensor: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
    """Split a real or complex tensor into (real, imag) tensors.

    Examples
    --------
    >>> re, im = _split_real_imag(torch.tensor([1.0 + 2.0j, 3.0 - 4.0j]))
    >>> re.tolist(), im.tolist()
    ([1.0, 3.0], [2.0, -4.0])
    """
    if torch.is_complex(tensor):
        return tensor.real, tensor.imag
    return tensor, torch.zeros_like(tensor)


@contextmanager
def _temporary_default_device(device: Optional[torch.device]):
    """Temporarily set PyTorch default device for external torchquad calls.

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


def _free_memory_bytes(device: torch.device) -> Optional[int]:
    """Return device memory available for a new allocation, or None when unknown."""
    if device.type == "cuda" and torch.cuda.is_available():
        try:
            free, _total = torch.cuda.mem_get_info(device)
            allocated = torch.cuda.memory_allocated(device)
            reserved = torch.cuda.memory_reserved(device)
            reusable_cache = max(0, int(reserved) - int(allocated))
            return int(free) + reusable_cache
        except Exception:  # pragma: no cover
            try:
                properties = torch.cuda.get_device_properties(device)
                reserved = torch.cuda.memory_reserved(device)
                return max(0, int(properties.total_memory) - int(reserved))
            except Exception:
                return None
    if device.type == "cpu":
        if os.name == "nt":
            try:
                import ctypes

                class _MemoryStatusEx(ctypes.Structure):
                    _fields_ = [
                        ("dwLength", ctypes.c_ulong),
                        ("dwMemoryLoad", ctypes.c_ulong),
                        ("ullTotalPhys", ctypes.c_ulonglong),
                        ("ullAvailPhys", ctypes.c_ulonglong),
                        ("ullTotalPageFile", ctypes.c_ulonglong),
                        ("ullAvailPageFile", ctypes.c_ulonglong),
                        ("ullTotalVirtual", ctypes.c_ulonglong),
                        ("ullAvailVirtual", ctypes.c_ulonglong),
                        ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                    ]

                stat = _MemoryStatusEx()
                stat.dwLength = ctypes.sizeof(stat)
                if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat)):
                    return int(min(stat.ullAvailPhys, stat.ullAvailPageFile))
            except Exception:  # pragma: no cover
                return None
        try:
            return int(os.sysconf("SC_AVPHYS_PAGES") * os.sysconf("SC_PAGE_SIZE"))
        except (AttributeError, ValueError, OSError):  # pragma: no cover
            return None
    return None


def elements_budget(
    device=None,
    dtype: Optional[torch.dtype] = None,
    *,
    cap: Optional[int] = None,
    minimum: int = 1 << 12,
) -> int:
    """Return maximum integrand elements per chunk within free device memory.

    Examples
    --------
    >>> budget = elements_budget(device="cpu", dtype=torch.float64)
    >>> (1 << 12) <= budget <= MAX_ELEMENTS_PER_EVALUATION
    True
    """
    cap = MAX_ELEMENTS_PER_EVALUATION if cap is None else int(cap)
    minimum = min(minimum, cap)
    device = torch.device(device) if device is not None else torch.device("cpu")
    try:
        itemsize = torch.empty(0, dtype=dtype).element_size() if dtype is not None else 8
    except (RuntimeError, TypeError):  # pragma: no cover
        itemsize = 8
    bytes_per_element = max(1, 2 * itemsize * TEMPORARIES_PER_EVALUATION)

    free = _free_memory_bytes(device)
    if free is None:
        return cap
    budget = int(free * MEMORY_FRACTION_PER_EVALUATION) // bytes_per_element
    return max(minimum, min(cap, budget))


def _explicit_chunk_size(chunk_size_params: Any) -> Optional[int]:
    """Return positive integer chunk cap from chunk_size_params, or None."""
    if chunk_size_params is None or isinstance(chunk_size_params, str):
        return None
    if isinstance(chunk_size_params, bool) or not isinstance(
        chunk_size_params, (int, np.integer)
    ):
        return None
    return int(chunk_size_params) if int(chunk_size_params) > 0 else None


def _release_memory(device: Optional[torch.device] = None) -> None:
    """Release cached allocator blocks after an out-of-memory failure."""
    gc.collect()
    if torch.cuda.is_available():
        try:
            torch.cuda.empty_cache()
        except Exception:  # pragma: no cover
            pass


def _is_out_of_memory_error(exc: BaseException) -> bool:
    """Return True when exc signals a CPU or CUDA allocation failure."""
    if isinstance(exc, MemoryError):
        return True
    cuda_oom = getattr(torch.cuda, "OutOfMemoryError", None)
    if cuda_oom is not None and isinstance(exc, cuda_oom):
        return True
    message = str(exc).lower()
    return (
        "out of memory" in message
        or "can't allocate memory" in message
        or "cannot allocate memory" in message
        or "defaultcpuallocator" in message
    )


def _chunked_with_oom_retry(
    n_values: int,
    chunk: int,
    evaluate: Callable[[int, int], Any],
    *,
    label: str = "integrand evaluation",
    device: Optional[torch.device] = None,
) -> List[Any]:
    """Evaluate slices of 0..n_values, halving chunk size on out-of-memory.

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


def _resolve_device_dtype(
    device: Optional[torch.device], dtype: Optional[torch.dtype]
) -> Tuple[torch.device, torch.dtype, torch.dtype]:
    """Return (device, compute_dtype, param_dtype), defaulting to float64 on CPU and CUDA."""
    if device is None:
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    device = torch.device(device)
    if dtype is None:
        dtype = torch.float64
    return device, _real_dtype(dtype), dtype


def _resolve_refined_device_dtype(
    device: Optional[torch.device], dtype: Optional[torch.dtype]
) -> Tuple[torch.device, torch.dtype, torch.dtype]:
    """Return (device, compute_dtype, param_dtype) in float64 unless overridden."""
    return _resolve_device_dtype(device, dtype)


def _noise_limited_tol(tol: float, dtype: torch.dtype) -> float:
    """Clamp relative tolerance tol above the rounding-noise floor of dtype.

    Examples
    --------
    >>> _noise_limited_tol(1e-9, torch.float64)
    1e-09
    >>> _noise_limited_tol(1e-9, torch.float32) > 1e-6
    True
    """
    try:
        eps = float(torch.finfo(dtype).eps)
    except (TypeError, ValueError):  # pragma: no cover
        return tol
    return max(float(tol), 32.0 * eps)


def clear_caches() -> None:
    """Drop cached quadrature nodes, grids, and compiled lambdify callables."""
    _cached_rule.cache_clear()
    _cached_gk_pair.cache_clear()
    _cached_gk15_panels.cache_clear()
    _cached_legendre_ref.cache_clear()
    _cached_gk_ref.cache_clear()
    _cached_cvz_tensor.cache_clear()
    _cached_uniform_gk_panels.cache_clear()
    _gauss_kronrod_nodes_weights.cache_clear()
    _cvz_weights.cache_clear()
    _legendre_nodes_weights.cache_clear()
    _default_module_mapping.cache_clear()
    _GRID_CACHE.clear()
    TorchSymPy._lambdify_cache.clear()

# ============================================================================
# 3. SymPy-to-PyTorch Function Mapping (`lambdify` Backend)
# ============================================================================

def _scalar_safe_unary(
    torch_fn: Callable[[torch.Tensor], torch.Tensor],
    math_fn: Optional[Callable[[float], float]] = None,
) -> Callable[[Any], Any]:
    """Dispatch tensors to torch_fn and Python floats to 64-bit math_fn when valid."""
    def _wrapped(x: Any) -> Any:
        if torch.is_tensor(x):
            return torch_fn(x)
        if math_fn is not None and isinstance(x, (int, float)) and not isinstance(x, bool):
            try:
                return math_fn(float(x))
            except ValueError:
                pass
        return torch_fn(_as_float_tensor(x))

    return _wrapped


def _torch_sqrt(x: Any):
    """Square root preserving Python weak-scalar floats, tensor dtypes, and complex inputs."""
    if isinstance(x, (int, float)) and not isinstance(x, bool) and x >= 0:
        return math.sqrt(float(x))
    return torch.sqrt(_as_float_tensor(x))


class _ComplexErf(torch.autograd.Function):
    @staticmethod
    def forward(ctx, x):
        ctx.save_for_backward(x)
        out = scipy_special.erf(x.detach().cpu().numpy())
        return torch.as_tensor(out, device=x.device, dtype=x.dtype)

    @staticmethod
    def backward(ctx, grad_output):
        x, = ctx.saved_tensors
        grad_x = (2.0 / math.sqrt(math.pi)) * torch.exp(-x * x)
        return grad_output * grad_x.conj()


class _ComplexErfc(torch.autograd.Function):
    @staticmethod
    def forward(ctx, x):
        ctx.save_for_backward(x)
        out = scipy_special.erfc(x.detach().cpu().numpy())
        return torch.as_tensor(out, device=x.device, dtype=x.dtype)

    @staticmethod
    def backward(ctx, grad_output):
        x, = ctx.saved_tensors
        grad_x = -(2.0 / math.sqrt(math.pi)) * torch.exp(-x * x)
        return grad_output * grad_x.conj()


def _torch_erf(x: Any) -> Any:
    """Error function supporting real PyTorch tensors and Wirtinger complex autograd."""
    if torch.is_tensor(x):
        if torch.is_complex(x):
            return _ComplexErf.apply(x)
        return torch.erf(_as_float_tensor(x))
    return scipy_special.erf(x)


def _torch_erfc(x: Any) -> Any:
    """Complementary error function supporting real tensors and complex autograd."""
    if torch.is_tensor(x):
        if torch.is_complex(x):
            return _ComplexErfc.apply(x)
        return torch.erfc(_as_float_tensor(x))
    return scipy_special.erfc(x)


def _torch_gamma(x: Any) -> Any:
    """Differentiable Gamma function using Euler reflection for negative reals.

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
    positive = x_f > 0
    # mask both branches so torch.where backward stays finite everywhere
    safe_pos = torch.where(positive, x_f, torch.ones_like(x_f))
    safe_neg = torch.where(positive, torch.ones_like(x_f), 1.0 - x_f)
    gamma_pos = torch.exp(torch.lgamma(safe_pos))
    gamma_neg = math.pi / (torch.sin(math.pi * x_f) * torch.exp(torch.lgamma(safe_neg)))
    return torch.where(positive, gamma_pos, gamma_neg)


def _torch_heaviside(x: Any, value_at_zero: Any = 0.0) -> torch.Tensor:
    """Heaviside step function accepting SymPy's optional value_at_zero argument.

    Examples
    --------
    >>> _torch_heaviside(torch.tensor([-1.0, 0.0, 2.0]), 0.5).tolist()
    [0.0, 0.5, 1.0]
    """
    x_f = _as_float_tensor(x)
    if torch.is_tensor(value_at_zero):
        values = value_at_zero.to(device=x_f.device, dtype=x_f.dtype)
        values = values.expand_as(x_f) if values.ndim else torch.full_like(x_f, float(values))
    else:
        values = torch.full_like(x_f, float(value_at_zero))
    return torch.heaviside(x_f, values)


@lru_cache(maxsize=1)
def _default_module_mapping() -> Dict[str, Any]:
    """Return cached SymPy-to-PyTorch function mapping for lambdify."""
    u = _scalar_safe_unary
    return {
        "sin": u(torch.sin, math.sin),"cos": u(torch.cos, math.cos), "tan": u(torch.tan, math.tan),
        "asin": u(torch.asin, math.asin), "acos": u(torch.acos, math.acos), "atan": u(torch.atan, math.atan),
        "atan2": torch.atan2,
        "sinh": u(torch.sinh, math.sinh), "cosh": u(torch.cosh, math.cosh), "tanh": u(torch.tanh, math.tanh),
        "asinh": u(torch.asinh, math.asinh), "acosh": u(torch.acosh, math.acosh), "atanh": u(torch.atanh, math.atanh),
        "exp": u(torch.exp, math.exp), "log": u(torch.log, math.log), "ln": u(torch.log, math.log),
        "log10": u(torch.log10, math.log10), "log2": u(torch.log2, math.log2),
        "expm1": u(torch.expm1, math.expm1), "log1p": u(torch.log1p, math.log1p),
        "erf": _torch_erf, "erfc": _torch_erfc, "gamma": _torch_gamma,
        "loggamma": u(torch.lgamma, math.lgamma),
        "sqrt": _torch_sqrt, "Pow": torch.pow,
        "conjugate": u(torch.conj), "conj": u(torch.conj),
        "re": u(torch.real), "im": u(torch.imag), "arg": u(torch.angle),
        "Abs": u(torch.abs, abs), "sign": u(torch.sign),
        "floor": u(torch.floor, math.floor), "ceiling": u(torch.ceil, math.ceil),
        "Min": torch.minimum, "Max": torch.maximum,
        "Heaviside": _torch_heaviside,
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
    "gk15": "gauss-kronrod",
}


@lru_cache(maxsize=64)
def _legendre_nodes_weights(n: int) -> Tuple[np.ndarray, np.ndarray]:
    """Return cached Gauss-Legendre nodes and weights on [-1, 1].

    Examples
    --------
    >>> nodes, weights = _legendre_nodes_weights(3)
    >>> round(float(weights.sum()), 12)
    2.0
    """
    nodes, weights = scipy_special.roots_legendre(n)
    return np.asarray(nodes, dtype=np.float64), np.asarray(weights, dtype=np.float64)


@lru_cache(maxsize=32)
def _gauss_kronrod_nodes_weights(
    n_gauss: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return embedded Laurie (1997) Gauss-Kronrod (nodes_k, weights_k, weights_g) on [-1, 1].

    Examples
    --------
    >>> z, wk, wg = _gauss_kronrod_nodes_weights(7)
    >>> len(z), round(float(wk.sum()), 12), round(float(wg.sum()), 12)
    (15, 2.0, 2.0)
    """
    n = int(n_gauss)
    if n < 1:
        raise ValueError(f"Gauss-Kronrod requires n_gauss >= 1; got {n}")
    size = 2 * n + 2
    a = np.zeros(size, dtype=np.float64)
    k = np.arange(1, size, dtype=np.float64)
    b = np.concatenate(([2.0], k ** 2 / (4.0 * k ** 2 - 1.0)))

    s = np.zeros(n // 2 + 2, dtype=np.float64)
    t = np.zeros(n // 2 + 2, dtype=np.float64)
    t[1] = b[n + 1]

    for m_idx in range(n - 1):
        u = 0.0
        for k_idx in range((m_idx + 1) // 2, -1, -1):
            l_idx = m_idx - k_idx
            u += (
                (a[k_idx + n + 1] - a[l_idx]) * t[k_idx + 1]
                + b[k_idx + n + 1] * s[k_idx]
                - b[l_idx] * s[k_idx + 1]
            )
            s[k_idx + 1] = u
        s, t = t, s

    for j in range(n // 2, -1, -1):
        s[j + 1] = s[j]

    for m_idx in range(n - 1, 2 * n - 2):
        u = 0.0
        j = 0
        for k_idx in range(m_idx + 1 - n, (m_idx - 1) // 2 + 1):
            l_idx = m_idx - k_idx
            j = n - 1 - l_idx
            u -= (
                (a[k_idx + n + 1] - a[l_idx]) * t[j + 1]
                + b[k_idx + n + 1] * s[j + 1]
                - b[l_idx] * s[j + 2]
            )
            s[j + 1] = u
        k_idx = (m_idx + 1) // 2
        if m_idx % 2 == 0:
            a[k_idx + n + 1] = (
                a[k_idx] + (s[j + 1] - b[k_idx + n + 1] * s[j + 2]) / t[j + 2]
            )
        else:
            b[k_idx + n + 1] = s[j + 1] / s[j + 2]
        s, t = t, s

    a[2 * n] = a[n - 1] - b[2 * n] * s[1] / t[1]
    diag = a[: 2 * n + 1]
    if np.any(b[1 : 2 * n + 1] <= 0):
        raise ValueError(f"Real Gauss-Kronrod extension failed for n_gauss={n}")
    off = np.sqrt(b[1 : 2 * n + 1])
    vals, vecs = scipy_linalg.eigh_tridiagonal(diag, off)
    idx = np.argsort(vals)
    nodes_k = np.asarray(vals[idx], dtype=np.float64)
    weights_k = np.asarray(2.0 * vecs[0, idx] ** 2, dtype=np.float64)

    _, weights_g_raw = _legendre_nodes_weights(n)
    weights_g = np.zeros_like(weights_k)
    weights_g[1::2] = weights_g_raw
    return nodes_k, weights_k, weights_g


@lru_cache(maxsize=32)
def _cvz_weights(n_terms: int) -> np.ndarray:
    """Return Cohen-Villegas-Zagier (2000) optimal alternating-series weights.

    Examples
    --------
    >>> w = _cvz_weights(16)
    >>> terms = np.array([((-1) ** k) / (k + 1) for k in range(16)])
    >>> abs(float(np.dot(w, terms)) - math.log(2.0)) < 1e-12
    True
    """
    n = int(n_terms)
    if n < 2:
        return np.ones(max(1, n), dtype=np.float64)
    # decimal avoids float64 cancellation in high-order chebyshev recurrences
    with localcontext() as ctx:
        ctx.prec = max(120, 3 * n + 40)
        s = Decimal(3) + Decimal(8).sqrt()
        d = (s ** n + (Decimal(1) / s) ** n) / Decimal(2)
        b = Decimal(-1)
        c = -d
        weights = np.zeros(n, dtype=np.float64)
        for k in range(n):
            c = b - c
            weights[k] = float(((-1) ** k) * c / d)
            b = Decimal(2) * (k + n) * (k - n) * b / Decimal((2 * k + 1) * (k + 1))
    return weights


@lru_cache(maxsize=256)
def _cached_gk_pair(
    a: float, b: float, n_gauss: int, device: torch.device, dtype: torch.dtype
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Return cached (coords, weights_k, weights_g) for (G_n, K_{2n+1}) on [a, b]."""
    nodes_k, weights_k, weights_g = _gauss_kronrod_nodes_weights(int(n_gauss))
    nodes_t = torch.as_tensor(nodes_k, device=device, dtype=dtype)
    wk_t = torch.as_tensor(weights_k, device=device, dtype=dtype)
    wg_t = torch.as_tensor(weights_g, device=device, dtype=dtype)
    half = 0.5 * (b - a)
    mid = 0.5 * (b + a)
    return half * nodes_t + mid, half * wk_t, half * wg_t


@lru_cache(maxsize=128)
def _cached_gk15_panels(
    a: float, b: float, n: int, device: torch.device, dtype: torch.dtype
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, int, float]:
    """Return cached composite G7-K15 panel nodes and weights on [a, b]."""
    if n < 1:
        raise ValueError(f"Gauss-Kronrod rule requires N>=1; got N={n}")
    n_panels = max(1, (int(n) + 7) // 15)
    edges = torch.linspace(float(a), float(b), n_panels + 1, device=device, dtype=dtype)
    lo, hi = edges[:-1].unsqueeze(1), edges[1:].unsqueeze(1)
    mid = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo)
    nodes_k, weights_k, weights_g = _gauss_kronrod_nodes_weights(7)
    ref_z = torch.as_tensor(nodes_k, device=device, dtype=dtype).unsqueeze(0)
    ref_wk = torch.as_tensor(weights_k, device=device, dtype=dtype).unsqueeze(0)
    ref_wg = torch.as_tensor(weights_g, device=device, dtype=dtype).unsqueeze(0)
    coords = (mid + half * ref_z).reshape(-1)
    wk = (half * ref_wk).reshape(-1)
    wg = (half * ref_wg).reshape(-1)
    panel_width = float((b - a) / n_panels)
    return coords, wk, wg, n_panels, panel_width


@lru_cache(maxsize=256)
def _cached_rule(
    name: str, a: float, b: float, n: int, device: torch.device, dtype: torch.dtype
) -> Tuple[torch.Tensor, torch.Tensor]:
    """Return cached read-only (coords, weights) for a built-in 1D quadrature rule."""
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
        coords = 0.5 * (b - a) * nodes_t + 0.5 * (b + a)
        return coords, 0.5 * (b - a) * weights_t

    if name == "gauss-kronrod":
        coords, wk, _, _, _ = _cached_gk15_panels(a, b, n, device, dtype)
        return coords, wk

    raise ValueError(f"Unknown quadrature rule: {name}")  # pragma: no cover


@lru_cache(maxsize=64)
def _cached_legendre_ref(
    n_nodes: int, device: torch.device, dtype: torch.dtype
) -> Tuple[torch.Tensor, torch.Tensor]:
    """Return cached reference [-1, 1] Gauss-Legendre tensors on (device, dtype)."""
    ref_nodes, ref_weights = _legendre_nodes_weights(int(n_nodes))
    return (
        torch.as_tensor(ref_nodes, device=device, dtype=dtype),
        torch.as_tensor(ref_weights, device=device, dtype=dtype),
    )


@lru_cache(maxsize=64)
def _cached_gk_ref(
    n_gauss: int, device: torch.device, dtype: torch.dtype
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Return cached reference [-1, 1] Gauss-Kronrod tensors on (device, dtype)."""
    ref_nodes, ref_wk, ref_wg = _gauss_kronrod_nodes_weights(int(n_gauss))
    return (
        torch.as_tensor(ref_nodes, device=device, dtype=dtype),
        torch.as_tensor(ref_wk, device=device, dtype=dtype),
        torch.as_tensor(ref_wg, device=device, dtype=dtype),
    )


@lru_cache(maxsize=64)
def _cached_cvz_tensor(
    n_terms: int, device: torch.device, dtype: torch.dtype
) -> torch.Tensor:
    """Return cached CVZ alternating-series weights tensor on (device, dtype)."""
    return torch.as_tensor(_cvz_weights(int(n_terms)), device=device, dtype=dtype)


@lru_cache(maxsize=128)
def _cached_uniform_gk_panels(
    a: float,
    b: float,
    n_panels: int,
    n_gauss: int,
    device: torch.device,
    dtype: torch.dtype,
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
    """Return cached (boundaries, flat_nodes, p_wk, p_wg) for uniform GK panels on [a, b]."""
    boundaries = torch.linspace(float(a), float(b), int(n_panels) + 1, device=device, dtype=dtype)
    p_nodes, p_wk, p_wg = _panel_gk_nodes_weights(boundaries, int(n_gauss))
    flat_nodes = p_nodes.reshape(int(n_panels) * (2 * int(n_gauss) + 1), 1)
    return boundaries, flat_nodes, p_wk, p_wg


def _panel_nodes_weights(boundaries: torch.Tensor, n_nodes: int):
    """Return (panels, n_nodes) Gauss-Legendre nodes and weights across boundaries."""
    nodes, weights = _cached_legendre_ref(int(n_nodes), boundaries.device, boundaries.dtype)
    lower, upper = boundaries[:-1], boundaries[1:]
    middle = 0.5 * (lower + upper)
    half = 0.5 * (upper - lower)
    return (
        middle.unsqueeze(1) + half.unsqueeze(1) * nodes.unsqueeze(0),
        half.unsqueeze(1) * weights.unsqueeze(0),
    )


def _panel_gk_nodes_weights(boundaries: torch.Tensor, n_gauss: int):
    """Return (panels, 2*n_gauss+1) Gauss-Kronrod (nodes, wk, wg) across boundaries."""
    nodes, wk, wg = _cached_gk_ref(int(n_gauss), boundaries.device, boundaries.dtype)
    lower, upper = boundaries[:-1], boundaries[1:]
    middle = 0.5 * (lower + upper)
    half = 0.5 * (upper - lower)
    return (
        middle.unsqueeze(1) + half.unsqueeze(1) * nodes.unsqueeze(0),
        half.unsqueeze(1) * wk.unsqueeze(0),
        half.unsqueeze(1) * wg.unsqueeze(0),
    )


def _golden_quasi_uniform_points(
    a: float, b: float, n_points: int, *, device: torch.device, dtype: torch.dtype
) -> torch.Tensor:
    """Return sorted stratified Golden-ratio jittered probe points on [a, b].

    Examples
    --------
    >>> pts = _golden_quasi_uniform_points(0.0, 1.0, 8, device=torch.device("cpu"), dtype=torch.float64)
    >>> len(pts), bool(torch.all((pts > 0.0) & (pts < 1.0)))
    (8, True)
    """
    idx = torch.arange(1, n_points + 1, device=device, dtype=dtype)
    frac = torch.remainder(idx * 0.6180339887498949, 1.0)
    pts, _ = torch.sort(a + (b - a) * ((idx - 0.5 + 0.3 * (frac - 0.5)) / n_points))
    return pts


def _count_sign_flips(vals: torch.Tensor) -> int:
    """Return maximum sign-reversal count along leading axis across batch columns.

    Examples
    --------
    >>> _count_sign_flips(torch.tensor([[1.0], [-1.0], [1.0], [-1.0]]))
    3
    """
    re_part = vals.real if torch.is_complex(vals) else vals
    flips = int(torch.max((re_part[:-1] * re_part[1:] < 0).sum(dim=0)).item())
    if torch.is_complex(vals):
        im_flips = int(torch.max((vals.imag[:-1] * vals.imag[1:] < 0).sum(dim=0)).item())
        flips = max(flips, im_flips)
    return flips


def _apply_golden_panel_guard(
    gk_err: torch.Tensor,
    eval_points_fn: Callable[[torch.Tensor], torch.Tensor],
    boundaries: torch.Tensor,
    sample_b: int,
    *,
    dtype: torch.dtype,
) -> Tuple[torch.Tensor, int]:
    """Augment panel error with interior Golden-ratio vs midpoint discrepancy."""
    n_panels = int(boundaries.numel()) - 1
    lows, highs = boundaries[:-1], boundaries[1:]
    golden_pts = lows + 0.6180339887498949 * (highs - lows)
    mid_pts = 0.5 * (lows + highs)
    g_vals = eval_points_fn(golden_pts)
    m_vals = eval_points_fn(mid_pts)
    panel_h = (highs - lows).unsqueeze(1)
    anomaly = (panel_h * torch.abs(g_vals - m_vals)).max()
    if float(gk_err.max().item()) < 1e-3 * float(anomaly.item()):
        gk_err = torch.maximum(gk_err, 0.1 * anomaly.to(dtype))
    return gk_err, 2 * n_panels * sample_b


def _is_precision_stalled(
    cur_rel: float,
    prev_rel: Optional[float],
    eps_mach: float,
    ceiling: Optional[float] = None,
) -> bool:
    """Return True when relative error is inside round-off regime and stops halving.

    Examples
    --------
    >>> _is_precision_stalled(1e-13, 1.2e-13, 2.22e-16)
    True
    >>> _is_precision_stalled(0.5, 0.5, 2.22e-16)
    False
    """
    max_rel = 1e4 * eps_mach if ceiling is None else ceiling
    return (
        prev_rel is not None
        and cur_rel <= max_rel
        and cur_rel >= 0.5 * prev_rel
    )


# ============================================================================
# 5. Symbolic Structure Recognition (Fast-Path Planners)
# ============================================================================

SEPARABLE_START_NODES = 2 ** 11 + 1
SEPARABLE_MAX_NODES = 2 ** 21 + 1
SEPARABLE_TOL = 1e-9


def _is_finite_bound(bound) -> bool:
    """``True`` when an integration bound is a concrete finite number."""
    if bound in (oo, -oo):
        return False
    try:
        return math.isfinite(float(bound))
    except (TypeError, ValueError):
        return False


def _is_real_valued(expr) -> bool:
    """Conservative test: ``True`` when ``expr`` is real for real parameters."""
    return not expr.has(sympy_I, sympy_re, sympy_im, sympy_conjugate)


def _extract_oscillatory_phases(expr, variables) -> List[Any]:
    # collect real phase arguments from sin, cos, and complex exp factors
    var_set = set(variables)
    if not hasattr(expr, "atoms"):
        return []
    phases: List[Any] = []
    for node in expr.atoms(sympy_sin, sympy_cos):
        arg = node.args[0]
        if any(arg.has(v) for v in var_set) and _is_real_valued(arg):
            phases.append(arg)
    for node in expr.atoms(sympy_exp):
        arg = node.args[0]
        if not any(arg.has(v) for v in var_set) or not arg.has(sympy_I):
            continue
        imag_terms = []
        for term in Add.make_args(sympy_expand(arg)):
            if term.has(sympy_I) and any(term.has(v) for v in var_set):
                candidate = sympy_expand(term / sympy_I)
                if _is_real_valued(candidate):
                    imag_terms.append(candidate)
        if imag_terms:
            phases.append(Add(*imag_terms))
    return phases


def _split_additive_by_vars(expr, variables):
    """Split ``expr`` into a variable-free part plus one part per variable.

    Returns ``(constant_part, {variable: part})``, or ``None`` when a term of
    the expanded expression involves two integration variables at once (the
    integrand is then genuinely coupled and cannot be separated).

    Examples
    --------
    >>> import sympy as sp
    >>> x, y, a = sp.symbols("x y a", real=True)
    >>> _split_additive_by_vars(a + x**2 + 2 * y, [x, y])
    (a, {x: x**2, y: 2*y})
    >>> _split_additive_by_vars(x * y, [x, y]) is None
    True
    """
    parts: Dict[Symbol, List[Any]] = {variable: [] for variable in variables}
    constant: List[Any] = []
    for term in Add.make_args(sympy_expand(expr)):
        involved = [variable for variable in variables if term.has(variable)]
        if not involved:
            constant.append(term)
        elif len(involved) == 1:
            parts[involved[0]].append(term)
        else:
            return None
    return Add(*constant), {variable: Add(*terms) for variable, terms in parts.items()}


@dataclass
class _SeparableFactor:
    """One 1D factor ``Int amplitude * exp(i phase) dvariable``."""

    variable: Symbol
    lower: float
    upper: float
    amplitude: Any
    phase: Any


@dataclass
class _SeparablePlan:
    """Factorised form of a multi-dimensional integral.

    The value of the integral is::

        take(outer, take(trig, coeff * exp(i*const_phase) * prod(factors)))

    with ``trig`` in ``{None, "cos", "sin"}`` (real / imaginary part of the
    product) and ``outer`` in ``{None, "re", "im"}`` for an integrand that was
    wrapped in SymPy's ``re()`` / ``im()``.
    """

    coeff: Any
    const_phase: Any
    factors: List[_SeparableFactor]
    trig: Optional[str]
    outer: Optional[str]


def _separable_plan(integral: Integral) -> Optional[_SeparablePlan]:
    """Try to factorise ``integral`` into independent 1D integrals.

    ``None`` is returned whenever the integrand does not have the required
    shape, in which case the caller falls back to the tensor-product solvers.
    Recognised integrands are products of

    * factors depending on at most one integration variable,
    * ``exp(...)`` with an additively separable argument,
    * at most one ``cos(...)`` / ``sin(...)`` with an additively separable
      argument (its cofactors must then be real-valued),

    optionally wrapped in ``re(...)`` / ``im(...)``.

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

    amplitudes: Dict[Symbol, List[Any]] = {variable: [] for variable in variables}
    phases: Dict[Symbol, Any] = {variable: Integer(0) for variable in variables}
    coeff_factors: List[Any] = []
    const_phase: Any = Integer(0)
    trig: Optional[str] = None

    for factor in Mul.make_args(function):
        involved = [variable for variable in variables if factor.has(variable)]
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
            constant_part, variable_parts = split
            if constant_part != 0:
                coeff_factors.append(sympy_exp(constant_part))
            for variable, part in variable_parts.items():
                if part != 0:
                    amplitudes[variable].append(sympy_exp(part))
            continue

        if len(involved) != 1:
            return None
        amplitudes[involved[0]].append(factor)

    factors = [
        _SeparableFactor(
            variable=variable,
            lower=bounds[variable][0],
            upper=bounds[variable][1],
            amplitude=Mul(*amplitudes[variable]) if amplitudes[variable] else Integer(1),
            phase=phases[variable],
        )
        for variable in variables
    ]
    coeff = Mul(*coeff_factors) if coeff_factors else Integer(1)

    if trig is not None:
        # Re/Im may only be pulled out of the product when everything else is
        # real; otherwise the factorisation would silently change the result.
        cofactors = [coeff] + [factor.amplitude for factor in factors]
        if not all(_is_real_valued(cofactor) for cofactor in cofactors):
            return None

    return _SeparablePlan(
        coeff=coeff, const_phase=const_phase, factors=factors, trig=trig, outer=outer
    )


SHIFT_INVARIANT_START_NODES = 8
SHIFT_INVARIANT_MAX_NODES = 1024
SHIFT_INVARIANT_TOL = 1e-9
SHIFT_INVARIANT_MAX_OPS = 200
SHIFT_INVARIANT_BREAKPOINT_TOL = 1e-15


@dataclass
class _ShiftAxis:
    """One integration axis of a shift-invariant integrand.

    The integration variable enters the integrand only through
    ``coordinate = sign * (parameter - variable)``; the panel boundaries needed
    for that axis are ``sign * parameter + offset_lower`` and
    ``sign * parameter + offset_upper``.
    """

    variable: Symbol
    parameter: Symbol
    coordinate: Symbol
    sign: int
    offset_lower: float
    offset_upper: float


@dataclass
class _ShiftInvariantPlan:
    """Convolution form of an integral: kernel plus one axis description."""

    kernel: Any
    axes: List[_ShiftAxis]


def _shift_invariant_plan(integral: Integral, parameters) -> Optional[_ShiftInvariantPlan]:
    """Recognise ``Int h(p1 - v1, p2 - v2) dv1 dv2`` (a convolution).

    ``parameters`` are the free symbols of the surrounding expression that may
    play the role of the screen coordinates.  ``None`` is returned when the
    integrand does not have that shape, or when it has more than two
    integration variables, or when a bound is not a finite number - the caller
    then falls back to the tensor-product solvers.

    Examples
    --------
    >>> import sympy as sp
    >>> x0, X = sp.symbols("x0 X", real=True)
    >>> plan = _shift_invariant_plan(
    ...     sp.Integral(sp.cos((X - x0)**2 + 1) / ((X - x0)**2 + 1), (x0, -1, 1)), [X]
    ... )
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
        symbol
        for symbol in parameters
        if function.has(symbol) and symbol not in variables
    ]
    if len(candidates) < len(variables) or len(candidates) > 4:
        return None

    for assignment in permutations(candidates, len(variables)):
        for signs in product((1, -1), repeat=len(variables)):
            substitution = {}
            coordinates = []
            for variable, parameter, sign in zip(variables, assignment, signs):
                coordinate = Dummy("u_" + variable.name, real=True)
                coordinates.append(coordinate)
                # sign=+1: u = parameter - variable; sign=-1: u = variable - parameter.
                substitution[variable] = (
                    parameter - coordinate if sign > 0 else parameter + coordinate
                )
            kernel = function.subs(substitution, simultaneous=True)
            if any(kernel.has(parameter) for parameter in assignment):
                # (x - x0)^2 is often stored expanded, e.g. inside a sqrt, so
                # the parameter only cancels after expanding; simplify() is the
                # last resort and is skipped for large expressions, where it
                # could cost more than the integration itself.
                kernel = sympy_expand(kernel)
            if any(kernel.has(parameter) for parameter in assignment):
                if count_ops(kernel) > SHIFT_INVARIANT_MAX_OPS:
                    continue
                kernel = sympy_simplify(kernel)
                if any(kernel.has(parameter) for parameter in assignment):
                    continue

            axes = []
            for variable, parameter, sign, coordinate, (lower, upper) in zip(
                variables, assignment, signs, coordinates, bounds
            ):
                # sign=+1: u runs over [parameter-upper, parameter-lower];
                # sign=-1: u runs over [lower-parameter, upper-parameter].
                offsets = (-upper, -lower) if sign > 0 else (lower, upper)
                axes.append(
                    _ShiftAxis(
                        variable=variable,
                        parameter=parameter,
                        coordinate=coordinate,
                        sign=sign,
                        offset_lower=offsets[0],
                        offset_upper=offsets[1],
                    )
                )
            return _ShiftInvariantPlan(kernel=kernel, axes=axes)
    return None


def _panel_boundaries(corners: np.ndarray, tol: float = SHIFT_INVARIANT_BREAKPOINT_TOL):
    """Return distinct rounded panel boundaries of corners and inverse indices."""
    scale = max(1.0, float(np.abs(corners).max()) if corners.size else 1.0)
    step = tol * scale
    rounded = np.round(corners / step) * step
    boundaries, inverse = np.unique(rounded, return_inverse=True)
    return boundaries, inverse


OSCILLATORY_INF_TOL = 1e-11
OSCILLATORY_INF_START_PANELS = 24
OSCILLATORY_INF_MAX_PANELS = 64
OSCILLATORY_INF_GK_GAUSS = 15


@dataclass
class _OscillatoryInfinitePlan:
    """1D infinite/semi-infinite integral Int envelope(x) * trig(omega*x + phi0) dx."""

    variable: Symbol
    lower: Any
    upper: Any
    envelope: Any
    omega: Any
    phase0: Any
    kind: str
    outer: Optional[str] = None


def _extract_linear_phase(arg_expr, variable: Symbol) -> Optional[Tuple[Any, Any]]:
    """Return (omega, phase0) when arg_expr == omega*variable + phase0.

    Examples
    --------
    >>> import sympy as sp
    >>> x, p = sp.symbols("x p", real=True)
    >>> _extract_linear_phase(p * x + 1, x)
    (p, 1)
    >>> _extract_linear_phase(x**2, x) is None
    True
    """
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


def _oscillatory_infinite_plan(integral: Integral) -> Optional[_OscillatoryInfinitePlan]:
    """Recognise 1D infinite/semi-infinite integrals with a linear harmonic factor.

    Examples
    --------
    >>> import sympy as sp
    >>> x, p = sp.symbols("x p", real=True)
    >>> plan = _oscillatory_infinite_plan(
    ...     sp.Integral(sp.cos(p * x) / sp.sqrt(x**2 + 1), (x, 0, sp.oo))
    ... )
    >>> plan.kind, plan.omega
    ('cos', p)
    """
    limits = list(integral.limits)
    if len(limits) != 1 or len(limits[0]) != 3:
        return None
    variable, lower, upper = limits[0]
    lower_inf = lower in (-oo, oo)
    upper_inf = upper in (-oo, oo)
    if not (lower_inf or upper_inf):
        return None
    if lower == upper:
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
            arg = sympy_expand(factor.args[0])
            if arg.has(sympy_I):
                # separate real damping terms and imaginary linear phase inside exp(...)
                real_terms = []
                imag_terms = []
                for term in Add.make_args(arg):
                    if term.has(sympy_I):
                        cand = sympy_expand(term / sympy_I)
                        if _is_real_valued(cand):
                            imag_terms.append(cand)
                        else:
                            real_terms = None
                            break
                    else:
                        real_terms.append(term)
                if real_terms is not None and imag_terms:
                    linear = _extract_linear_phase(Add(*imag_terms), variable)
                    if linear is not None:
                        osc_kind = "exp_i"
                        omega_expr, phase0_expr = linear
                        if real_terms:
                            envelope_factors.append(sympy_exp(Add(*real_terms)))
                        continue

        if factor.has(sympy_sin, sympy_cos, tan):
            return None
        envelope_factors.append(factor)

    if osc_kind is None:
        return None

    envelope = Mul(*envelope_factors) if envelope_factors else Integer(1)
    if not _is_real_valued(envelope):
        return None
    # skip super-exponential gaussian damping where compactified quadrature is already spectral
    if any(
        isinstance(node, sympy_exp) and diff(node.args[0], variable, 2) != 0
        for node in envelope_factors
    ):
        return None
    if _extract_oscillatory_phases(envelope, [variable]):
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


def _prepare_real_param_batch(
    free_symbols: Sequence[Symbol],
    params_list: Sequence[Any],
    *,
    device: torch.device,
    dtype: torch.dtype,
) -> Optional[Tuple[Dict[Symbol, torch.Tensor], Tuple[int, ...], int]]:
    """Broadcast real parameter inputs onto (flat_dict, batch_shape, n_values), or None if complex."""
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
    return flat, batch_shape, n_values


# ============================================================================
# 6. `TorchExpr`: Compiled Integrand, Truncation Analysis & Quadrature Backends
# ============================================================================


@dataclass
class TorchExpr:
    """Compiled PyTorch integrand or callable together with finite domain metadata.

    Examples
    --------
    >>> import sympy as sp
    >>> from torchsympy import TorchSymPy
    >>> x = sp.Symbol("x", real=True)
    >>> texpr = TorchSymPy().torchify(sp.Integral(sp.exp(-x**2), (x, -sp.oo, sp.oo)))
    >>> re_val, _ = texpr.torch_integrate_batched(N=121, method="gauss-legendre")
    >>> round(float(re_val), 6)
    1.772454
    """

    func: Callable
    domain: List[List[float]]
    dim: int
    n_params: int
    sympy_integrand: Any = None
    sympy_integral: Any = None
    variables: Optional[List[Symbol]] = None
    raw_domain: Optional[List[Tuple[float, float, bool, bool]]] = None
    explicit_cov_eps: bool = False
    cov_metadata: Optional[List[Dict[str, Any]]] = None
    last_result: Optional[IntegrationResult] = None

    def _effective_domain(
        self, *, is_open_rule: bool, dtype: torch.dtype
    ) -> List[List[float]]:
        # open quadrature rules avoid endpoints naturally; use machine-safe open bounds
        if not is_open_rule or self.explicit_cov_eps or self.raw_domain is None:
            return [[float(b[0]), float(b[1])] for b in self.domain]
        try:
            eps_mach = float(torch.finfo(_real_dtype(dtype) or torch.float64).eps)
        except (TypeError, ValueError):
            eps_mach = 2.22e-16
        guard = 16.0 * eps_mach
        out: List[List[float]] = []
        for raw_lo, raw_hi, lo_open, hi_open in self.raw_domain:
            span = raw_hi - raw_lo
            lo_shift = min(guard * max(1.0, abs(raw_lo)), 0.25 * span) if lo_open else 0.0
            hi_shift = min(guard * max(1.0, abs(raw_hi)), 0.25 * span) if hi_open else 0.0
            out.append([raw_lo + lo_shift, raw_hi - hi_shift])
        return out

    @staticmethod
    def _rule_simpson(a: float, b: float, N: int, *, device=None, dtype=None):
        """Return composite Simpson nodes and weights on [a, b] (odd N >= 3)."""
        return _cached_rule("simpson", float(a), float(b), int(N), device, dtype)

    @staticmethod
    def _rule_trapezoid(a: float, b: float, N: int, *, device=None, dtype=None):
        """Return composite trapezoid nodes and weights on [a, b] (N >= 2)."""
        return _cached_rule("trapezoid", float(a), float(b), int(N), device, dtype)

    @staticmethod
    def _rule_gauss_legendre(a: float, b: float, N: int, *, device=None, dtype=None):
        """Return Gauss-Legendre nodes and weights mapped from [-1, 1] to [a, b]."""
        return _cached_rule("gauss-legendre", float(a), float(b), int(N), device, dtype)

    @staticmethod
    def _rule_gauss_kronrod(a: float, b: float, N: int, *, device=None, dtype=None):
        """Return composite G7-K15 nodes and Kronrod weights on [a, b]."""
        return _cached_rule("gauss-kronrod", float(a), float(b), int(N), device, dtype)

    @staticmethod
    def _resolve_quadrature_rule(method: Union[str, QuadratureRule, None]) -> QuadratureRule:
        """Map a rule name or user callable to an (a, b, N) -> (x, w) callable."""
        if callable(method):
            return method

        method_name = "simpson" if method is None else str(method).strip().lower()
        rule_name = _RULE_ALIASES.get(method_name)
        if rule_name is None:
            raise ValueError(
                "Unknown integration method. Expected one of "
                "{'simpson', 'trapezoid', 'gauss-legendre', 'gauss-kronrod'} or a callable. "
                f"Got: {method}"
            )

        def rule(a, b, N, *, device=None, dtype=None):
            return _cached_rule(rule_name, float(a), float(b), int(N), device, dtype)

        return rule

    # ------------------------------------------------------------------
    # Input & tensor-shape normalisation
    # ------------------------------------------------------------------
    @staticmethod
    def _is_scalar_like(x: Any) -> bool:
        """Return ``True`` for scalar-like values.

        This is intentionally permissive: besides builtin numeric types, it
        treats SymPy/mpmath numeric scalars as scalar-like if they can be
        coerced to ``float`` or ``complex``.
        """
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
        """Best-effort conversion of scalars / arrays / SymPy numbers to a tensor.

        ``torch.as_tensor`` cannot infer a dtype for some scalar-like types
        (``mpmath.mpf``, ``sympy.Float``, object-dtype numpy arrays), so those
        are coerced to builtin ``float``/``complex`` first.
        """
        if torch.is_tensor(value):
            return value.to(device=device, dtype=dtype) if dtype is not None else value.to(device=device)

        try:  # fast path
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
                # Object arrays typically hold SymPy/mpmath numbers.
                try:
                    array = array.astype(np.float64)
                except (TypeError, ValueError):
                    array = np.vectorize(complex, otypes=[np.complex128])(array)
            return torch.as_tensor(array, device=device)

        # Scalar fallback: coerce to builtin numeric types (complex first so
        # that the imaginary part is never silently dropped).
        try:
            return torch.as_tensor(complex(value), device=device)
        except (TypeError, ValueError):
            return torch.as_tensor(float(value), device=device, dtype=dtype)

    @staticmethod
    def _normalize_params_values(
        params_values: Any, n_params: int, *, device, dtype
    ) -> Tuple[torch.Tensor, Tuple[int, ...]]:
        """Normalize parameter inputs into a 2D tensor and its batch shape.

        Accepted input formats are:

        - ``None`` when ``n_params == 0``,
        - a tensor of shape ``(..., n_params)``, or
        - a list/tuple of length ``n_params`` whose elements are scalars or
          tensors with the same shape.

        Returns
        -------
        params_flat : torch.Tensor
            Shape ``(batch_size, n_params)``.
        batch_shape : tuple[int, ...]
            Shape the results have to be reshaped to.
        """
        if params_values is None:
            if n_params != 0:
                raise ValueError(f"Expected {n_params} params; got None")
            return torch.empty((1, 0), device=device, dtype=dtype), ()

        if torch.is_tensor(params_values) or isinstance(params_values, np.ndarray):
            params_tensor = TorchExpr._to_tensor(params_values, device=device)
            if params_tensor.ndim == 0 or params_tensor.shape[-1] != n_params:
                raise ValueError(
                    "params_values last dimension must be n_params="
                    f"{n_params}; got shape={tuple(params_tensor.shape)}"
                )
            batch_shape = tuple(params_tensor.shape[:-1])
            batch_size = math.prod(batch_shape) if batch_shape else 1
            params_flat = params_tensor.reshape(batch_size, n_params).to(device=device, dtype=dtype)
            return params_flat, batch_shape

        if not isinstance(params_values, (list, tuple)):
            params_values = [params_values]
        if len(params_values) != n_params:
            raise ValueError(f"Expected {n_params} params; got {len(params_values)}")

        tensors = [TorchExpr._to_tensor(value, device=device) for value in params_values]

        batch_shape: Tuple[int, ...] = ()
        for tensor in tensors:
            if tensor.ndim > 0:
                batch_shape = tuple(tensor.shape)
                break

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

        params_tensor = torch.stack(aligned, dim=-1) if aligned else torch.empty(
            batch_shape + (0,), device=device, dtype=dtype
        )
        if dtype is not None:
            params_tensor = params_tensor.to(dtype=dtype)
        batch_size = math.prod(batch_shape) if batch_shape else 1
        return params_tensor.reshape(batch_size, n_params), batch_shape

    @staticmethod
    def _align_values(values: Any, n_points: int, n_batch: int, *, device) -> torch.Tensor:
        """Coerce an integrand result to the shape ``(n_points, n_batch)``.

        The integrand is called with points of shape ``(n_points, 1)`` and
        parameters of shape ``(1, n_batch)``, so a correct result broadcasts to
        ``(n_points, n_batch)``.  Constant or partially-broadcast results (for
        instance an integrand that does not depend on the parameters) are
        expanded here instead of being rejected.
        """
        values = values if torch.is_tensor(values) else TorchExpr._to_tensor(values, device=device)
        if values.device != device:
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
            row_ok = rows in (n_points, 1)
            col_ok = cols in (n_batch, 1)
            if not (row_ok and col_ok) and (rows, cols) == (n_batch, n_points):
                # Only transpose when the result cannot be read as
                # (points, batch); doing it unconditionally corrupted the
                # results whenever n_points == n_batch.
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
        """Build a ``(start, stop) -> (points, weights)`` accessor for the grid.

        Small tensor-product grids are materialised once (fastest); larger ones
        are generated on the fly by index arithmetic, so a ``dim``-dimensional
        rule with ``N`` points per axis never needs ``N**dim * dim`` numbers in
        memory at the same time.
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
                for weight_1d in weights_1d[1:]:
                    weights = torch.kron(weights, weight_1d)

            def take(start: int, stop: int):
                return grid[start:stop], weights[start:stop]

            return n_points, take

        # ``cartesian_prod`` varies the last axis fastest; mirror that here.
        strides = [1] * dim
        for axis in range(dim - 2, -1, -1):
            strides[axis] = strides[axis + 1] * sizes[axis + 1]

        def take_lazy(start: int, stop: int):
            flat_index = torch.arange(start, stop, device=device)
            columns = []
            weights = None
            for axis in range(dim):
                index = torch.div(flat_index, strides[axis], rounding_mode="floor") % sizes[axis]
                columns.append(coords_1d[axis][index])
                weight = weights_1d[axis][index]
                weights = weight if weights is None else weights * weight
            return torch.stack(columns, dim=1), weights

        return n_points, take_lazy

    @staticmethod
    def _cached_grid_chunker(key, coords_1d, weights_1d):
        """``_make_grid_chunker`` with a small cache of materialised grids."""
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
    def torchquad_integrate(self, params_values=None, method=None, N: int = 21, dtype=None):
        """Integrate this TorchExpr using a single torchquad call (default Simpson)."""
        from torchquad import Simpson

        if method is None:
            method = Simpson()

        if params_values is None:
            param_values: List[Any] = []
        elif torch.is_tensor(params_values) or isinstance(params_values, np.ndarray):
            param_values = list(params_values.reshape(-1)) if params_values.ndim else [params_values]
        elif isinstance(params_values, (list, tuple)):
            param_values = list(params_values)
        else:
            param_values = [params_values]

        if len(param_values) != self.n_params:
            raise ValueError(f"Expected {self.n_params} params; got {len(param_values)}")

        converted: Dict[torch.device, List[torch.Tensor]] = {}

        def params_on(device: torch.device) -> List[torch.Tensor]:
            cached = converted.get(device)
            if cached is None:
                cached = [
                    self._to_tensor(value, device=device, dtype=dtype) for value in param_values
                ]
                converted[device] = cached
            return cached

        def integrand(domain_points: torch.Tensor) -> torch.Tensor:
            points = domain_points.to(dtype=dtype) if dtype is not None else domain_points
            values = self.func(
                *(points[:, i] for i in range(points.shape[1])), *params_on(points.device)
            )
            out = values if torch.is_tensor(values) else torch.as_tensor(values, device=points.device)
            if dtype is not None and out.is_floating_point():
                out = out.to(dtype=dtype)
            return out

        domain_tensor = torch.as_tensor(
            self.domain, dtype=dtype if dtype is not None else torch.float64
        )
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
        """Evaluate vectorized quadrature via torchquad with optional OOM-safe chunking."""
        if method is None:
            from torchquad import Simpson

            method = Simpson()

        params = list(params_values) if params_values is not None else []
        inferred_device = device if device is not None else next(
            (p.device for p in params if torch.is_tensor(p)), None
        )
        inferred_dtype = dtype if dtype is not None else next(
            (p.dtype for p in params if torch.is_tensor(p) and p.is_floating_point()), torch.float64
        )
        chunk_size_params = self._resolve_chunk_size_params(
            chunk_size_params, params, N, inferred_device, inferred_dtype
        )
        method_cls_name = type(method).__name__.lower()
        vec_is_open = "gauss" in method_cls_name
        eff_domain = self._effective_domain(is_open_rule=vec_is_open, dtype=inferred_dtype)
        domain_tensor = torch.as_tensor(eff_domain, dtype=inferred_dtype, device=inferred_device)

        def integrate_with(local_params: Sequence[Any]):
            def integrand(domain_points: torch.Tensor):
                dev = domain_points.device
                tensors = [self._to_tensor(p, device=dev) for p in local_params]
                max_param_ndim = max((p.ndim for p in tensors), default=0)
                target_shape = [-1] + [1] * max_param_ndim
                var_args = [domain_points[:, i].view(*target_shape) for i in range(self.dim)]
                return self.func(*var_args, *tensors)

            with _temporary_default_device(inferred_device):
                return method.integrate(
                    integrand,
                    dim=self.dim,
                    N=N ** max(self.dim, 1),
                    integration_domain=domain_tensor,
                )

        if chunk_size_params is None:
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
                    "vectorized quadrature ran out of memory; retrying in chunks of {} values",
                    recovery,
                )
                result = self._integrate_in_param_chunks(params, integrate_with, recovery)
        else:
            result = self._integrate_in_param_chunks(params, integrate_with, chunk_size_params)

        if torch.is_tensor(result) and result.ndim > 0 and result.shape[-1] == 1:
            result = result.squeeze(-1)
        return _split_real_imag(result)

    @staticmethod
    def _is_auto_chunk_size(chunk_size_params: Any) -> bool:
        """True for the literal string ``"auto"`` (case/space insensitive)."""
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
        """Turn the user's ``chunk_size_params`` into a chunk size or ``None``.

        ``None`` means "do not chunk", i.e. the plain single-call behaviour of
        the vectorized solver; a positive integer is used as given; only the
        literal string ``"auto"`` asks for a chunk size to be chosen here.
        """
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
            raise ValueError(f"chunk_size_params must be positive; got {chunk_size_params}")
        return int(chunk_size_params)

    def _recovery_chunk_size_params(
        self, params: Sequence[Any], N: int, device=None, dtype=None
    ) -> int:
        """Chunk size to retry with after a failed single-call evaluation.

        Uses the device-aware budget, and in any case at most half of the mesh,
        so that the retry is guaranteed to be strictly smaller than the call
        that just failed.  ``_integrate_in_param_chunks`` keeps halving from
        there if the retry fails too.
        """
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
        """Chunk size for ``chunk_size_params="auto"``, or ``None`` for "no chunking".

        The integrand is evaluated on ``n_quadrature_points x n_parameter_values``
        numbers.  Rather than letting a large parameter mesh fail with an
        allocation error, cap that product at :func:`elements_budget`, i.e. at
        the smaller of :data:`MAX_ELEMENTS_PER_EVALUATION` and what fits in the
        free memory of ``device``; the result is unchanged, only the peak
        memory (and a Python loop) differ.
        """
        batch_sizes = [
            int(np.prod(np.shape(p)))
            for p in params
            if not self._is_scalar_like(p) and np.ndim(p) > 0
        ]
        if not batch_sizes:
            return None
        batch_size = max(batch_sizes)

        # N is points per dimension; the total quadrature nodes evaluated
        # will be N ** dim.
        points = max(1, N ** max(self.dim, 1))
        budget = elements_budget(device, dtype)
        if points * batch_size <= budget:
            return None

        chunk = max(1, budget // points)
        logger.debug(
            "vectorized quadrature: {} parameter values x ~{} quadrature points "
            "exceeds the {} element budget; chunking into groups of {}",
            batch_size, points, budget, chunk,
        )
        return chunk

    def _integrate_in_param_chunks(
        self,
        params: Sequence[Any],
        integrate_with: Callable[[Sequence[Any]], Any],
        chunk_size_params: int,
    ) -> torch.Tensor:
        """Apply ``integrate_with`` to slices of the parameter mesh, then stitch.

        All non-scalar parameters must share one common shape; they are
        flattened, sliced into chunks of at most ``chunk_size_params`` values,
        and the per-chunk results are concatenated and reshaped back to that
        common shape.
        """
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

        # A chunk that still does not fit is retried after halving, so an
        # optimistic chunk_size_params slows the run down instead of aborting
        # it.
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
    def _integrate_batched_gk15(
        self,
        params_flat: torch.Tensor,
        eff_domain: List[List[float]],
        N: int,
        chunk_size_params: int,
        *,
        device: torch.device,
        compute_dtype: torch.dtype,
        complex_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, int]:
        """Evaluate single-pass 1D composite G7-K15 with QUADPACK dqk15 error rescaling."""
        batch_size = int(params_flat.shape[0])
        lo_b, hi_b = float(eff_domain[0][0]), float(eff_domain[0][1])
        coords, wk, wg, n_panels, panel_w = _cached_gk15_panels(
            lo_b, hi_b, int(N), device, compute_dtype
        )
        n_pts = int(coords.numel())
        eps_m = float(torch.finfo(compute_dtype).eps)
        wk_p = wk.view(n_panels, 15, 1)
        wg_p = wg.view(n_panels, 15, 1)
        wk_abs_p = wk_p.abs()
        var_arg = coords.unsqueeze(1)

        re_out = torch.empty(batch_size, device=device, dtype=compute_dtype)
        im_out = torch.zeros(batch_size, device=device, dtype=compute_dtype)
        err_out = torch.empty(batch_size, device=device, dtype=compute_dtype)

        for start_param in range(0, batch_size, chunk_size_params):
            stop_param = min(batch_size, start_param + chunk_size_params)
            n_batch = stop_param - start_param
            param_chunk = params_flat[start_param:stop_param, :]
            param_args = [param_chunk[:, idx].unsqueeze(0) for idx in range(self.n_params)]
            vals = self._align_values(
                self.func(var_arg, *param_args), n_pts, n_batch, device=device
            )
            vals_p = vals.view(n_panels, 15, n_batch)
            if torch.is_complex(vals_p):
                wk_c = wk_p.to(complex_dtype)
                wg_c = wg_p.to(complex_dtype)
                ik_p = (wk_c * vals_p.to(complex_dtype)).sum(dim=1)
                ig_p = (wg_c * vals_p.to(complex_dtype)).sum(dim=1)
                ik_tot = ik_p.sum(dim=0)
                re_out[start_param:stop_param] = ik_tot.real
                im_out[start_param:stop_param] = ik_tot.imag
                e_raw_p = (ik_p - ig_p).abs()
                mean_p = (ik_p / max(abs(panel_w), 1e-300)).unsqueeze(1)
                i_abs_p = (wk_abs_p * vals_p.abs()).sum(dim=1)
                i_asc_p = (wk_abs_p * (vals_p - mean_p).abs()).sum(dim=1)
            else:
                vals_r = vals_p.to(compute_dtype)
                ik_p = (wk_p * vals_r).sum(dim=1)
                ig_p = (wg_p * vals_r).sum(dim=1)
                re_out[start_param:stop_param] = ik_p.sum(dim=0)
                e_raw_p = (ik_p - ig_p).abs()
                mean_p = (ik_p / max(abs(panel_w), 1e-300)).unsqueeze(1)
                i_abs_p = (wk_abs_p * vals_r.abs()).sum(dim=1)
                i_asc_p = (wk_abs_p * (vals_r - mean_p).abs()).sum(dim=1)

            scaled_ratio = torch.clamp(
                (200.0 * e_raw_p / torch.clamp(i_asc_p, min=1e-300)) ** 1.5, max=1.0
            )
            e_panel = torch.maximum(50.0 * eps_m * i_abs_p, i_asc_p * scaled_ratio)
            err_out[start_param:stop_param] = e_panel.sum(dim=0)

        return re_out, im_out, err_out, n_pts

    def _run_batched_grid_pass(
        self,
        params_flat: torch.Tensor,
        rule: QuadratureRule,
        rule_key: Any,
        n_curr: int,
        dom_curr: List[List[float]],
        chunk_size_params: int,
        chunk_size_points: Optional[int],
        *,
        device: torch.device,
        compute_dtype: torch.dtype,
        complex_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, torch.Tensor, int]:
        """Evaluate one fixed tensor-product grid pass over params_flat."""
        batch_size = int(params_flat.shape[0])
        coords_1d: List[torch.Tensor] = []
        weights_1d: List[torch.Tensor] = []
        for bounds in dom_curr:
            lower_bound, upper_bound = (float(bounds[0]), float(bounds[1]))
            coords, weights = rule(
                lower_bound, upper_bound, n_curr, device=device, dtype=compute_dtype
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
            tuple((float(bounds[0]), float(bounds[1])) for bounds in dom_curr),
            int(n_curr),
            device,
            compute_dtype,
        )
        n_points, take_grid = self._cached_grid_chunker(grid_key, coords_1d, weights_1d)
        points_per_chunk = n_points if chunk_size_points is None else chunk_size_points

        re_out_local = torch.empty(batch_size, device=device, dtype=compute_dtype)
        im_out_local = torch.zeros(batch_size, device=device, dtype=compute_dtype)

        for start_param in range(0, batch_size, chunk_size_params):
            stop_param = min(batch_size, start_param + chunk_size_params)
            n_batch = stop_param - start_param
            param_chunk = params_flat[start_param:stop_param, :]
            param_args = [param_chunk[:, index].unsqueeze(0) for index in range(self.n_params)]

            re_acc = torch.zeros(n_batch, device=device, dtype=compute_dtype)
            im_acc = torch.zeros(n_batch, device=device, dtype=compute_dtype)
            saw_complex = False

            for start_point in range(0, n_points, points_per_chunk):
                stop_point = min(n_points, start_point + points_per_chunk)
                grid_chunk, weight_chunk = take_grid(start_point, stop_point)
                n_pts = stop_point - start_point
                var_args = [grid_chunk[:, index].unsqueeze(1) for index in range(self.dim)]
                values = self._align_values(
                    self.func(*var_args, *param_args), n_pts, n_batch, device=device
                )
                if torch.is_complex(values):
                    saw_complex = True
                    contribution = weight_chunk.to(complex_dtype) @ values.to(complex_dtype)
                    re_acc += contribution.real
                    im_acc += contribution.imag
                else:
                    re_acc += weight_chunk @ values.to(compute_dtype)

            re_out_local[start_param:stop_param] = re_acc
            if saw_complex:
                im_out_local[start_param:stop_param] = im_acc
        return re_out_local, im_out_local, int(coords_1d[0].numel())

    def _estimate_strip_truncation(
        self,
        params_flat: torch.Tensor,
        eff_domain: List[List[float]],
        *,
        device: torch.device,
        compute_dtype: torch.dtype,
        complex_dtype: torch.dtype,
    ) -> Optional[float]:
        """Integrate omitted 1D boundary strips with 32-node Gauss-Legendre when inset."""
        if self.dim != 1 or self.raw_domain is None:
            return None
        batch_size = int(params_flat.shape[0])
        raw_lo, raw_hi, lo_open, hi_open = self.raw_domain[0]
        used_lo, used_hi = eff_domain[0]
        eps_m = float(torch.finfo(compute_dtype).eps)
        span_r = raw_hi - raw_lo
        open_lo = raw_lo + (min(16.0 * eps_m * max(1.0, abs(raw_lo)), 0.25 * span_r) if lo_open else 0.0)
        open_hi = raw_hi - (min(16.0 * eps_m * max(1.0, abs(raw_hi)), 0.25 * span_r) if hi_open else 0.0)
        tail_total = 0.0
        gl_rule = self._resolve_quadrature_rule("gauss-legendre")
        has_strip = False
        for strip_lo, strip_hi, active in (
            (open_lo, used_lo, lo_open and (used_lo - open_lo > 1e-13)),
            (used_hi, open_hi, hi_open and (open_hi - used_hi > 1e-13)),
        ):
            if active and strip_hi > strip_lo:
                has_strip = True
                tc, tw = gl_rule(strip_lo, strip_hi, 32, device=device, dtype=compute_dtype)
                p_sub = params_flat[: min(batch_size, 64), :]
                p_args = [p_sub[:, idx].unsqueeze(0) for idx in range(self.n_params)]
                t_vals = self._align_values(
                    self.func(tc.reshape(-1, 1), *p_args), 32, p_sub.shape[0], device=device
                )
                if torch.is_complex(t_vals):
                    contrib = (tw.to(complex_dtype) @ t_vals.to(complex_dtype)).abs()
                else:
                    contrib = (tw @ t_vals.to(compute_dtype)).abs()
                tail_total += float(
                    torch.nan_to_num(contrib, nan=0.0, posinf=0.0, neginf=0.0).max().item()
                )
        return tail_total if has_strip else None

    def torch_integrate_batched(
        self,
        *,
        params_values=None,
        method: Union[str, QuadratureRule] = "simpson",
        N: int = 121,
        chunk_size_params: Union[int, str, None] = "auto",
        chunk_size_points: Optional[int] = None,
        device=None,
        dtype=None,
        return_error: bool = False,
        return_diagnostics: bool = False,
        return_info: bool = False,
        tol: float = 1e-8,
        strict: bool = False,
        on_nonconvergence: Optional[str] = None,
    ):
        """Evaluate batched tensor-product or single-pass G7-K15 quadrature.

        Examples
        --------
        >>> import sympy as sp
        >>> from torchsympy import TorchSymPy
        >>> x = sp.Symbol("x", real=True)
        >>> texpr = TorchSymPy().torchify(sp.Integral(sp.exp(-x**2), (x, -sp.oo, sp.oo)))
        >>> re_v, im_v, err_v = texpr.torch_integrate_batched(
        ...     N=255, method="gauss-kronrod", return_error=True
        ... )
        >>> round(float(re_v), 6), bool(float(err_v) < 1e-12)
        (1.772454, True)
        """
        if self.dim <= 0:
            raise ValueError(f"self.dim must be positive; got dim={self.dim}")
        if self.n_params < 0:
            raise ValueError(f"self.n_params must be non-negative; got n_params={self.n_params}")
        if len(self.domain) != self.dim:
            raise ValueError(f"self.domain must have length dim={self.dim}; got {len(self.domain)}")
        is_auto_chunk = chunk_size_params is None or self._is_auto_chunk_size(chunk_size_params)
        if not is_auto_chunk:
            if isinstance(chunk_size_params, bool) or not isinstance(
                chunk_size_params, (int, np.integer)
            ):
                raise ValueError(
                    f"chunk_size_params must be a positive int, 'auto', or None; got {chunk_size_params!r}"
                )
            if int(chunk_size_params) <= 0:
                raise ValueError(f"chunk_size_params must be positive; got {chunk_size_params}")
        if chunk_size_points is not None and chunk_size_points <= 0:
            raise ValueError(f"chunk_size_points must be positive; got {chunk_size_points}")

        device, compute_dtype, param_dtype = _resolve_device_dtype(device, dtype)
        complex_dtype = _complex_dtype(compute_dtype)
        params_flat, batch_shape = self._normalize_params_values(
            params_values, self.n_params, device=device, dtype=param_dtype
        )
        batch_size = int(params_flat.shape[0])
        if is_auto_chunk:
            n_pts_est = max(1, int(N) ** max(self.dim, 1))
            eff_chunk_params = max(
                1, min(batch_size, max(256, elements_budget(device, compute_dtype) // n_pts_est))
            )
        else:
            eff_chunk_params = int(chunk_size_params)
        chunk_size_params = eff_chunk_params

        rule = self._resolve_quadrature_rule(method)
        rule_key = method if callable(method) else str(method).strip().lower()
        rule_canon = None if callable(method) else _RULE_ALIASES.get(rule_key)
        is_open_rule = rule_canon in ("gauss-legendre", "gauss-kronrod")
        eff_domain = self._effective_domain(is_open_rule=is_open_rule, dtype=compute_dtype)
        need_err_or_diag = bool(return_error or return_diagnostics or return_info or strict)

        if rule_canon == "gauss-kronrod" and need_err_or_diag and self.dim == 1 and chunk_size_points is None:
            re_out, im_out, err_out, n_used_nodes = self._integrate_batched_gk15(
                params_flat,
                eff_domain,
                int(N),
                chunk_size_params,
                device=device,
                compute_dtype=compute_dtype,
                complex_dtype=complex_dtype,
            )
            re_res = re_out.reshape(batch_shape)
            im_res = im_out.reshape(batch_shape)
            err_res = err_out.reshape(batch_shape)
            disc_err = float(torch.max(err_out).item())
            scale = max(float(torch.max(torch.hypot(re_out, im_out)).item()), 1e-300)
            rel_err = disc_err / scale
            eff_tol = _noise_limited_tol(tol, compute_dtype)
        else:
            re_out, im_out, n_used_nodes = self._run_batched_grid_pass(
                params_flat,
                rule,
                rule_key,
                int(N),
                eff_domain,
                chunk_size_params,
                chunk_size_points,
                device=device,
                compute_dtype=compute_dtype,
                complex_dtype=complex_dtype,
            )
            re_res = re_out.reshape(batch_shape)
            im_res = im_out.reshape(batch_shape)
            if not need_err_or_diag:
                return re_res, im_res

            n_coarse = max(3, (int(N) // 2) | 1)
            if n_coarse == int(N):
                n_coarse = max(2, int(N) - 1)
            re_c, im_c, _ = self._run_batched_grid_pass(
                params_flat,
                rule,
                rule_key,
                n_coarse,
                eff_domain,
                chunk_size_params,
                chunk_size_points,
                device=device,
                compute_dtype=compute_dtype,
                complex_dtype=complex_dtype,
            )
            diff_mag = torch.hypot(re_out - re_c, im_out - im_c)
            err_res = diff_mag.reshape(batch_shape)
            disc_err = float(torch.max(diff_mag).item())
            scale = max(float(torch.max(torch.hypot(re_out, im_out)).item()), 1e-300)
            rel_err = disc_err / scale
            eff_tol = _noise_limited_tol(tol, compute_dtype)

        return self._finalize_batched_result(
            re_res=re_res,
            im_res=im_res,
            err_res=err_res,
            disc_err=disc_err,
            scale=scale,
            rel_err=rel_err,
            eff_tol=eff_tol,
            n_used_nodes=n_used_nodes,
            batch_size=batch_size,
            rule_key=rule_key,
            params_flat=params_flat,
            params_values=params_values,
            eff_domain=eff_domain,
            is_open_rule=is_open_rule,
            device=device,
            compute_dtype=compute_dtype,
            complex_dtype=complex_dtype,
            return_error=return_error,
            return_diagnostics=return_diagnostics,
            return_info=return_info,
            strict=strict,
            on_nonconvergence=on_nonconvergence,
        )

    def _finalize_batched_result(
        self,
        *,
        re_res: torch.Tensor,
        im_res: torch.Tensor,
        err_res: torch.Tensor,
        disc_err: float,
        scale: float,
        rel_err: float,
        eff_tol: float,
        n_used_nodes: int,
        batch_size: int,
        rule_key: Any,
        params_flat: torch.Tensor,
        params_values: Any,
        eff_domain: List[List[float]],
        is_open_rule: bool,
        device: torch.device,
        compute_dtype: torch.dtype,
        complex_dtype: torch.dtype,
        return_error: bool,
        return_diagnostics: bool,
        return_info: bool,
        strict: bool,
        on_nonconvergence: Optional[str],
    ):
        """Attach truncation checks, convergence status, warnings, and return shape."""
        trunc_est = (
            self._estimate_strip_truncation(
                params_flat,
                eff_domain,
                device=device,
                compute_dtype=compute_dtype,
                complex_dtype=complex_dtype,
            )
            if (return_diagnostics or strict)
            else None
        )

        trunc_tensor: Optional[torch.Tensor] = None
        trunc_non_decaying = False
        if return_info:
            trunc_tensor, trunc_non_decaying = self.estimate_truncation_error(
                params_values=params_values,
                device=device,
                dtype=compute_dtype,
                is_open_rule=is_open_rule,
            )

        converged = (rel_err <= eff_tol) and (disc_err <= max(eff_tol * scale, eff_tol))
        status = "converged" if converged else "underresolved"
        if trunc_tensor is not None:
            t_max = float(torch.nan_to_num(trunc_tensor, nan=0.0, posinf=float("inf")).max().item())
            if trunc_est is None:
                trunc_est = t_max
            val_norm = torch.hypot(re_res, im_res)
            trunc_limit = eff_tol * torch.clamp(val_norm, min=1.0)
            if converged and (trunc_non_decaying or bool(torch.any(trunc_tensor > trunc_limit))):
                status = "truncation_limited"
                converged = False

        if not converged and (return_diagnostics or return_info or strict):
            _emit_convergence_warning(
                f"batched quadrature with N={n_used_nodes} did not meet tolerance {eff_tol:.2e} "
                f"(estimated relative error {rel_err:.2e}, absolute error {disc_err:.2e})",
                strict=strict,
                on_nonconvergence=on_nonconvergence,
                warning_cls=TruncationWarning if status == "truncation_limited" else IntegrationConvergenceWarning,
            )
        report = ConvergenceReport(
            converged=converged,
            status=status,
            error_estimate=disc_err,
            rel_error_estimate=rel_err,
            n_nodes=int(n_used_nodes),
            method=f"batched:{rule_key}",
            truncation_estimate=trunc_est,
            error_tensor=err_res,
            n_evaluations=int((n_used_nodes ** max(self.dim, 1)) * batch_size),
            strategy="batched",
        )
        if return_info:
            total_err = err_res + trunc_tensor if trunc_tensor is not None else err_res
            info = IntegrationResult(
                real=re_res,
                imag=im_res,
                error_estimate=total_err,
                quadrature_error=err_res,
                truncation_error=trunc_tensor,
                converged=converged,
                status=status,
                n_nodes=int(n_used_nodes),
                n_evaluations=report.n_evaluations,
                strategy="batched",
                details={"method": rule_key},
            )
            self.last_result = info
            return info
        if return_error and return_diagnostics:
            return re_res, im_res, err_res, report
        if return_error:
            return re_res, im_res, err_res
        if return_diagnostics:
            return re_res, im_res, report
        return re_res, im_res

    def _estimate_de_axis_truncation(
        self,
        axis_idx: int,
        meta: Dict[str, Any],
        eff_domain: List[List[float]],
        eval_along_axis: Callable[[int, torch.Tensor], torch.Tensor],
        cross_volume: float,
        total_trunc: torch.Tensor,
        *,
        device: torch.device,
        compute_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, bool]:
        """Estimate boundary tail error for a Takahasi-Mori double-exponential axis."""
        non_decaying = False
        a_dom, b_dom = float(eff_domain[axis_idx][0]), float(eff_domain[axis_idx][1])
        step_h = min(0.25, 0.1 * (b_dom - a_dom))
        orig_lower_inf = bool(meta.get("orig_lower_inf", False))
        orig_upper_inf = bool(meta.get("orig_upper_inf", False))
        check_low = orig_lower_inf and orig_upper_inf
        check_high = orig_lower_inf or orig_upper_inf
        for is_active, boundary, direction in (
            (check_low, a_dom, 1.0),
            (check_high, b_dom, -1.0),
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
            sign_flip = (real_part[0] * real_part[1] < 0) | (real_part[1] * real_part[2] < 0)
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
        eval_along_axis: Callable[[int, torch.Tensor], torch.Tensor],
        cross_volume: float,
        total_trunc: torch.Tensor,
        *,
        is_open_rule: bool,
        eps_mach: float,
        device: torch.device,
        compute_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, bool]:
        """Estimate omitted tail error via local power-law fitting near open endpoints."""
        non_decaying = False
        lower_inf = bool(meta.get("lower_is_inf", False))
        upper_inf = bool(meta.get("upper_is_inf", False))
        open_low, open_high = meta["open_interval"]
        width = float(open_high) - float(open_low)
        for is_active, sing_pt, direction in (
            (lower_inf, float(open_low), 1.0),
            (upper_inf, float(open_high), -1.0),
        ):
            if not is_active:
                continue
            if self.explicit_cov_eps or not is_open_rule:
                eps_val = float(meta.get("inset_eps", 0.0))
            else:
                eps_val = min(16.0 * eps_mach * max(1.0, abs(sing_pt)), 0.25 * width)
            if eps_val <= 0.0:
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
            gamma12 = 1.0 + torch.log(
                torch.clamp(g2, min=1e-300) / torch.clamp(g1, min=1e-300)
            ) / denom12
            gamma23 = 1.0 + torch.log(
                torch.clamp(g3, min=1e-300) / torch.clamp(g2, min=1e-300)
            ) / denom23
            gamma = torch.minimum(gamma12, gamma23)

            real_part = vals.real if torch.is_complex(vals) else vals
            osc = (
                (real_part[0] * real_part[1] < 0)
                | (real_part[1] * real_part[2] < 0)
                | (real_part[2] * real_part[3] < 0)
            )
            if torch.is_complex(vals):
                im_part = vals.imag
                osc = osc | (im_part[0] * im_part[1] < 0) | (im_part[1] * im_part[2] < 0)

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
        is_open_rule: bool = True,
    ) -> Tuple[Optional[torch.Tensor], bool]:
        """Estimate error introduced by truncating or insetting infinite endpoints."""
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

        eff_domain = self._effective_domain(is_open_rule=is_open_rule, dtype=compute_dtype)
        midpoints = [0.5 * (float(bounds[0]) + float(bounds[1])) for bounds in eff_domain]
        other_widths = [max(1e-30, float(bounds[1]) - float(bounds[0])) for bounds in eff_domain]
        eps_mach = float(torch.finfo(compute_dtype).eps)

        with torch.no_grad():
            param_args = [params_flat[:, idx].unsqueeze(0) for idx in range(self.n_params)]

            def eval_along_axis(axis_idx: int, t_pts: torch.Tensor) -> torch.Tensor:
                n_pts = int(t_pts.numel())
                var_args = [
                    t_pts.reshape(n_pts, 1)
                    if d_idx == axis_idx
                    else torch.full((n_pts, 1), midpoints[d_idx], device=device, dtype=compute_dtype)
                    for d_idx in range(self.dim)
                ]
                return self._align_values(self.func(*var_args, *param_args), n_pts, batch_size, device=device)

            for axis_idx, meta in enumerate(self.cov_metadata):
                if not meta.get("is_infinite", False):
                    continue
                cross_volume = 1.0
                for d_idx in range(self.dim):
                    if d_idx != axis_idx:
                        cross_volume *= other_widths[d_idx]

                if meta.get("method", "tangent") == "tanh-sinh":
                    total_trunc, axis_bad = self._estimate_de_axis_truncation(
                        axis_idx,
                        meta,
                        eff_domain,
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
                        eval_along_axis,
                        cross_volume,
                        total_trunc,
                        is_open_rule=is_open_rule,
                        eps_mach=eps_mach,
                        device=device,
                        compute_dtype=compute_dtype,
                    )
                non_decaying = non_decaying or axis_bad

        return total_trunc.reshape(batch_shape), non_decaying

    def _integrate_adaptive_1d(
        self,
        params_flat: torch.Tensor,
        eff_domain: List[List[float]],
        *,
        rtol_eff: float,
        atol_eff: float,
        n_gauss: int,
        start_panels: int,
        max_panels: int,
        chunk_p: int,
        eps_mach: float,
        device: torch.device,
        compute_dtype: torch.dtype,
        complex_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, torch.Tensor, bool, str, int, int, int]:
        """Run 1D adaptive Gauss-Kronrod refinement with Golden-ratio anti-aliasing probes."""
        batch_size = int(params_flat.shape[0])
        a_dom, b_dom = float(eff_domain[0][0]), float(eff_domain[0][1])
        n_probe = 64
        probe_pts = _golden_quasi_uniform_points(
            a_dom, b_dom, n_probe, device=device, dtype=compute_dtype
        )
        sample_b = min(batch_size, 16)
        sample_idx = torch.linspace(0, batch_size - 1, sample_b, device=device).long()
        with torch.no_grad():
            p_args = [params_flat[sample_idx, i].unsqueeze(0) for i in range(self.n_params)]
            p_vals = self._align_values(
                self.func(probe_pts.unsqueeze(1), *p_args), n_probe, sample_b, device=device
            )
            n_evals = n_probe * sample_b
            flips = _count_sign_flips(p_vals)

        n_panels = max(1, int(start_panels), flips)
        n_panels = min(
            max(1, int(max_panels)),
            1 << max(0, int(math.ceil(math.log2(max(1, n_panels))))),
        )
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

            val_chunks: List[torch.Tensor] = []
            err_chunks: List[torch.Tensor] = []
            for start_b in range(0, batch_size, chunk_p):
                stop_b = min(batch_size, start_b + chunk_p)
                nb = stop_b - start_b
                p_args = [
                    params_flat[start_b:stop_b, i].unsqueeze(0) for i in range(self.n_params)
                ]
                ik_acc = torch.zeros(nb, device=device, dtype=complex_dtype)
                err_acc = torch.zeros(nb, device=device, dtype=compute_dtype)
                panels_per_step = max(1, pts_budget // n_gk)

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
                    e_raw_p = torch.abs(panel_k - panel_g).to(compute_dtype)
                    wk_abs_sub = p_wk[p_start:p_stop].abs().unsqueeze(-1)
                    i_abs_p = (wk_abs_sub * raw_c.abs()).sum(dim=1).to(compute_dtype)
                    err_acc = err_acc + torch.maximum(e_raw_p, 50.0 * eps_mach * i_abs_p).sum(dim=0)

                val_chunks.append(ik_acc)
                err_chunks.append(err_acc)
            n_evals += n_pts_total * batch_size

            val_cur = torch.cat(val_chunks, dim=0)
            gk_err = torch.cat(err_chunks, dim=0)

            if n_panels <= 64:
                with torch.no_grad():
                    p_samp = [
                        params_flat[sample_idx, i].unsqueeze(0) for i in range(self.n_params)
                    ]
                    gk_err, extra_evals = _apply_golden_panel_guard(
                        gk_err,
                        lambda pts: self._align_values(
                            self.func(pts.unsqueeze(1), *p_samp),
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

        return val_cur, disc_err, converged, status, n_panels, n_panels * n_gk, n_evals

    def _integrate_adaptive_nd(
        self,
        params_flat: torch.Tensor,
        eff_domain: List[List[float]],
        *,
        rtol_eff: float,
        atol_eff: float,
        n_gauss: int,
        start_panels: int,
        max_panels: int,
        chunk_p: int,
        eps_mach: float,
        device: torch.device,
        compute_dtype: torch.dtype,
        complex_dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, torch.Tensor, bool, str, int, int, int]:
        """Run 2D/3D tensor-product adaptive Gauss-Kronrod refinement."""
        batch_size = int(params_flat.shape[0])
        max_p_nd = max(1, int(round(max_panels ** (1.0 / self.dim))))
        n_panels = max(1, min(int(start_panels), max_p_nd))
        n_gk = 2 * int(n_gauss) + 1
        n_evals = 0
        prev_val: Optional[torch.Tensor] = None
        prev_rel: Optional[float] = None
        stalled = 0
        status = "converged"
        converged = True

        while True:
            coords_k, wk_list, wg_list = [], [], []
            for bounds in eff_domain:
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
                1, min(n_pts_k, elements_budget(device, compute_dtype) // max(1, chunk_p))
            )

            ik_out = torch.zeros(batch_size, device=device, dtype=complex_dtype)
            ig_out = torch.zeros(batch_size, device=device, dtype=complex_dtype)

            for start_b in range(0, batch_size, chunk_p):
                stop_b = min(batch_size, start_b + chunk_p)
                nb = stop_b - start_b
                p_args = [
                    params_flat[start_b:stop_b, i].unsqueeze(0) for i in range(self.n_params)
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

        return val_cur, disc_err, converged, status, n_panels, n_panels * n_gk, n_evals

    def integrate_adaptive(
        self,
        params_values=None,
        *,
        rtol: float = 1e-9,
        atol: float = 1e-12,
        n_gauss: int = 7,
        start_panels: int = 4,
        max_panels: int = 16384,
        chunk_size_params: Optional[int] = 256,
        device=None,
        dtype=None,
        on_nonconvergence: str = "warn",
    ) -> IntegrationResult:
        """Evaluate adaptive batched (G_n, K_{2n+1}) quadrature with truncation checks.

        Examples
        --------
        >>> import sympy as sp
        >>> from torchsympy import TorchSymPy
        >>> x = sp.Symbol("x", real=True)
        >>> texpr = TorchSymPy().torchify(sp.Integral(sp.exp(-x**2), (x, -sp.oo, sp.oo)))
        >>> res = texpr.integrate_adaptive(rtol=1e-11)
        >>> res.converged, bool(float(res.error_estimate) < 1e-11)
        (True, True)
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
        eps_mach = float(torch.finfo(compute_dtype).eps)

        params_flat, batch_shape = self._normalize_params_values(
            params_values, self.n_params, device=device, dtype=param_dtype
        )
        batch_size = int(params_flat.shape[0])
        chunk_p = batch_size if chunk_size_params is None else max(1, int(chunk_size_params))
        eff_domain = self._effective_domain(is_open_rule=True, dtype=compute_dtype)

        runner = self._integrate_adaptive_1d if self.dim == 1 else self._integrate_adaptive_nd
        val_cur, disc_err, converged, status, n_panels, final_nodes, n_evals = runner(
            params_flat,
            eff_domain,
            rtol_eff=rtol_eff,
            atol_eff=atol_eff,
            n_gauss=n_gauss,
            start_panels=start_panels,
            max_panels=max_panels,
            chunk_p=chunk_p,
            eps_mach=eps_mach,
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
            params_values=params_values, device=device, dtype=compute_dtype, is_open_rule=True
        )
        total_err = quad_err + trunc_err if trunc_err is not None else quad_err
        final_target = atol_eff + rtol_eff * torch.hypot(re_res, im_res)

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
                    f"'tanh-sinh' or reducing cov_eps.",
                    warning_cls=TruncationWarning,
                )
            else:
                _handle_nonconvergence(
                    on_nonconvergence,
                    f"Adaptive Gauss-Kronrod quadrature exited with status='{status}' "
                    f"at {final_nodes} nodes/axis (max quadrature_error={max_q:.2e}, "
                    f"truncation_error={max_t:.2e}, rtol={rtol_eff:.2e}).",
                    warning_cls=IntegrationConvergenceWarning,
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

    def torch_differentiate(self, domain_points=None, params_values=None, argnums=None):
        """Compute batched reverse-mode Jacobians of self.func via vmap(jacrev(...))."""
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
        # jacrev returns a tuple whenever argnums is a sequence, including length one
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
    """Compiler from SymPy expressions/integrals to :class:`TorchExpr` objects."""

    #: memoises ``lambdify`` for repeated identical expressions built with the
    #: default module mapping.
    _lambdify_cache: Dict[Tuple[Any, Any, Tuple[Any, ...]], Callable] = {}
    _LAMBDIFY_CACHE_MAXSIZE = 256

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
        oscillatory_tail_integration: bool = True,
        oscillatory_integration: Optional[bool] = None,
        oscillatory_tol: float = OSCILLATORY_INF_TOL,
        oscillatory_max_panels: int = OSCILLATORY_INF_MAX_PANELS,
        nyquist_guard: bool = True,
        strict: bool = False,
        warn_on_nonconvergence: bool = True,
        on_nonconvergence: Optional[str] = None,
    ) -> None:
        """Create a compiler."""
        self.separable_integration = bool(separable_integration)
        self.separable_tol = float(separable_tol)
        self.separable_start_nodes = int(separable_start_nodes)
        self.separable_max_nodes = int(separable_max_nodes)
        self.shift_invariant_integration = bool(shift_invariant_integration)
        self.shift_invariant_tol = float(shift_invariant_tol)
        self.shift_invariant_start_nodes = int(shift_invariant_start_nodes)
        self.shift_invariant_max_nodes = int(shift_invariant_max_nodes)
        osc_flag = (
            oscillatory_tail_integration
            if oscillatory_integration is None
            else oscillatory_integration
        )
        self.oscillatory_tail_integration = bool(osc_flag)
        self.oscillatory_tol = float(oscillatory_tol)
        self.oscillatory_max_panels = int(oscillatory_max_panels)
        self.nyquist_guard = bool(nyquist_guard)
        self.strict = bool(strict)
        self.warn_on_nonconvergence = bool(warn_on_nonconvergence)
        self.on_nonconvergence = _normalize_policy(
            on_nonconvergence, strict=self.strict, warn=self.warn_on_nonconvergence
        )
        self.last_diagnostics: List[ConvergenceReport] = []
        self.last_result: Optional[IntegrationResult] = None

    _COV_ALIASES = {
        "tangent": "tangent",
        "tan": "tangent",
        "algebraic": "algebraic",
        "rational": "algebraic",
        "sinh-of-atanh": "sinh-of-atanh",
        "sinh_of_atanh": "sinh-of-atanh",
        "sinh_atanh": "sinh-of-atanh",
        "sinh-atanh": "sinh-of-atanh",
        "tanh-sinh": "tanh-sinh",
        "tanh_sinh": "tanh-sinh",
        "double-exponential": "tanh-sinh",
        "double_exponential": "tanh-sinh",
        "de": "tanh-sinh",
        "exp-sinh": "tanh-sinh",
        "exp_sinh": "tanh-sinh",
        "sinh-sinh": "tanh-sinh",
        "sinh_sinh": "tanh-sinh",
    }

    @staticmethod
    def _normalize_cov_method(change_of_variables_method: str) -> str:
        """Canonical name of a change-of-variables method."""
        method = str(change_of_variables_method).strip().lower()
        try:
            return TorchSymPy._COV_ALIASES[method]
        except KeyError:
            raise ValueError(
                "Unknown change_of_variables_method. Expected one of "
                "{'tangent', 'algebraic', 'sinh-of-atanh', 'tanh-sinh', 'double-exponential'}. "
                f"Got: {change_of_variables_method}"
            ) from None

    @staticmethod
    def _inset_open_interval(
        lower: float,
        upper: float,
        eps: float,
        *,
        inset_lower: bool = True,
        inset_upper: bool = True,
    ) -> List[float]:
        """Shrink an interval by eps at its singular open endpoint(s)."""
        lower, upper = float(lower), float(upper)
        eps = min(abs(float(eps)), 0.25 * (upper - lower))
        new_low = lower + eps if inset_lower else lower
        new_high = upper - eps if inset_upper else upper
        return [new_low, new_high]

    @staticmethod
    def _is_finite_number(bound) -> bool:
        """``True`` when ``bound`` is a concrete finite number."""
        if bound in (oo, -oo):
            return False
        try:
            return math.isfinite(float(bound))
        except (TypeError, ValueError):
            return False

    def _transform_limit_with_method(
        self, variable, lower, upper, *, change_of_variables_method: str, eps: float
    ):
        """Return (new_variable, substitution, jacobian, finite_domain, raw_entry, meta)."""
        method = self._normalize_cov_method(change_of_variables_method)

        lower_is_inf = lower == -oo or lower == oo
        upper_is_inf = upper == oo or upper == -oo

        if not lower_is_inf and not upper_is_inf:
            if self._is_finite_number(lower) and self._is_finite_number(upper):
                lo_f, hi_f = float(lower), float(upper)
                if method == "tanh-sinh":
                    t_var = Symbol(f"t_{variable.name}", real=True)
                    sh = (pi / 2) * sinh(t_var)
                    mid_s = 0.5 * (lo_f + hi_f)
                    half_s = 0.5 * (hi_f - lo_f)
                    mapped = mid_s + half_s * sympy_tanh(sh)
                    jacobian = half_s * (pi / 2) * sympy_cosh(t_var) / (sympy_cosh(sh) ** 2)
                    meta = {
                        "is_infinite": False,
                        "method": "tanh-sinh",
                        "lower_is_inf": False,
                        "upper_is_inf": False,
                        "open_interval": (-3.17, 3.17),
                        "inset_eps": 0.0,
                    }
                    return t_var, mapped, jacobian, [-3.17, 3.17], (-3.17, 3.17, False, False), meta
                meta = {
                    "is_infinite": False,
                    "method": "identity",
                    "lower_is_inf": False,
                    "upper_is_inf": False,
                    "open_interval": (lo_f, hi_f),
                    "inset_eps": 0.0,
                }
                return variable, variable, Integer(1), [lo_f, hi_f], (lo_f, hi_f, False, False), meta

            u_var = Symbol(f"u_{variable.name}", real=True)
            width = upper - lower
            mapped = lower + width * u_var
            logger.debug("affine change of variables for symbolic limits of {}", variable)
            meta = {
                "is_infinite": False,
                "method": "affine",
                "lower_is_inf": False,
                "upper_is_inf": False,
                "open_interval": (0.0, 1.0),
                "inset_eps": 0.0,
            }
            return u_var, mapped, width, [0.0, 1.0], (0.0, 1.0, False, False), meta

        t_var = Symbol(f"t_{variable.name}", real=True)

        if method == "tanh-sinh":
            sh = (pi / 2) * sinh(t_var)
            if lower == -oo and upper == oo:
                mapped = sinh(sh)
                jacobian = (pi / 2) * sympy_cosh(t_var) * sympy_cosh(sh)
            elif upper == oo:
                mapped = lower + sympy_exp(sh)
                jacobian = (pi / 2) * sympy_cosh(t_var) * sympy_exp(sh)
            elif lower == -oo:
                mapped = upper - sympy_exp(sh)
                jacobian = (pi / 2) * sympy_cosh(t_var) * sympy_exp(sh)
            else:
                raise ValueError(f"Unexpected limit pattern in tanh-sinh transform: ({lower}, {upper})")
            meta = {
                "is_infinite": True,
                "method": "tanh-sinh",
                "lower_is_inf": True,
                "upper_is_inf": True,
                "orig_lower_inf": lower == -oo,
                "orig_upper_inf": upper == oo,
                "open_interval": (-4.6, 4.6),
                "inset_eps": 0.0,
            }
            return t_var, mapped, jacobian, [-4.6, 4.6], (-4.6, 4.6, False, False), meta

        if method == "tangent":
            if lower == -oo and upper == oo:
                mapped = tan(t_var)
                open_interval = (float(-pi / 2), float(pi / 2))
                l_sing, u_sing = True, True
            elif upper == oo:
                mapped = lower + tan(t_var) ** 2
                open_interval = (0.0, float(pi / 2))
                l_sing, u_sing = False, True
            elif lower == -oo:
                mapped = upper - tan(t_var) ** 2
                open_interval = (0.0, float(pi / 2))
                l_sing, u_sing = False, True
            else:
                raise ValueError(f"Unexpected limit pattern in tangent transform: ({lower}, {upper})")

        elif method == "algebraic":
            if lower == -oo and upper == oo:
                mapped = t_var / (1 - t_var ** 2)
                open_interval = (-1.0, 1.0)
                l_sing, u_sing = True, True
            elif upper == oo:
                mapped = lower + t_var / (1 - t_var)
                open_interval = (0.0, 1.0)
                l_sing, u_sing = False, True
            elif lower == -oo:
                mapped = upper - t_var / (1 - t_var)
                open_interval = (0.0, 1.0)
                l_sing, u_sing = False, True
            else:
                raise ValueError(f"Unexpected limit pattern in algebraic transform: ({lower}, {upper})")

        else:
            core = sinh(atanh(t_var))
            if lower == -oo and upper == oo:
                mapped = core
                open_interval = (-1.0, 1.0)
                l_sing, u_sing = True, True
            elif upper == oo:
                mapped = lower + core ** 2
                open_interval = (0.0, 1.0)
                l_sing, u_sing = False, True
            elif lower == -oo:
                mapped = upper - core ** 2
                open_interval = (0.0, 1.0)
                l_sing, u_sing = False, True
            else:
                raise ValueError(f"Unexpected limit pattern in sinh-of-atanh transform: ({lower}, {upper})")

        # negate jacobian when (-oo, b] reverses orientation from b down to -oo
        raw_jac = diff(mapped, t_var)
        jacobian = -raw_jac if (lower == -oo and upper != oo) else raw_jac
        domain = self._inset_open_interval(
            open_interval[0],
            open_interval[1],
            eps,
            inset_lower=l_sing,
            inset_upper=u_sing,
        )
        raw_entry = (float(open_interval[0]), float(open_interval[1]), l_sing, u_sing)
        eff_eps = min(abs(float(eps)), 0.25 * (open_interval[1] - open_interval[0]))
        meta = {
            "is_infinite": True,
            "method": method,
            "lower_is_inf": l_sing,
            "upper_is_inf": u_sing,
            "open_interval": open_interval,
            "inset_eps": eff_eps,
        }
        return t_var, mapped, jacobian, domain, raw_entry, meta

    # ------------------------------------------------------------------
    # `lambdify` & nested definite integral compilation
    # ------------------------------------------------------------------
    def _default_modules(self) -> List[Dict[str, Any]]:
        """Return default SymPy-to-PyTorch mapping list for lambdify."""
        return [_default_module_mapping()]

    def _merge_lambdify_modules(self, modules, extra_mapping):
        """Merge modules with extra_mapping at highest priority."""
        if not extra_mapping:
            return modules
        if modules is None:
            modules = self._default_modules()
        if isinstance(modules, (list, tuple)):
            return [dict(extra_mapping), *modules]
        return [dict(extra_mapping), modules]

    def _lambdify(self, args, expr, modules, *, cacheable: bool):
        """Compile expr via lambdify with bounded structural memoisation."""
        if not cacheable:
            return lambdify(args, expr, modules=modules)

        key = (type(self), expr, tuple(args))
        cached = self._lambdify_cache.get(key)
        if cached is None:
            cached = lambdify(args, expr, modules=modules)
            if len(self._lambdify_cache) >= self._LAMBDIFY_CACHE_MAXSIZE:
                self._lambdify_cache.clear()
            self._lambdify_cache[key] = cached
        else:
            logger.debug("lambdify cache hit")
        return cached

    def _build_nested_definite_integral_callable(
        self, texpr: TorchExpr, n_params: int, *, inner_N: int = 61
    ):
        """Build numeric callable evaluating a nested definite integral in float64."""

        def eval_nested(*args):
            if len(args) != n_params:
                raise ValueError(f"Expected {n_params} nested integral params; got {len(args)}")

            def combine(re_val, im_val):
                if bool(torch.any(im_val != 0)):
                    return re_val + 1j * im_val
                return re_val

            if n_params == 0:
                return combine(*texpr.torch_integrate_batched(N=inner_N))

            tensors = torch.broadcast_tensors(*[_as_float_tensor(arg) for arg in args])
            batch_shape = tuple(tensors[0].shape)
            device = tensors[0].device
            dtype = torch.promote_types(tensors[0].dtype, torch.float64)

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
        cov_eps: Optional[float] = None,
    ):
        """Replace nested definite Integral nodes with batched callables."""
        if not hasattr(expr, "has") or not expr.has(Integral):
            return expr, {}

        expr_work = expr
        nested_mapping: Dict[str, Callable] = {}
        counter = 0

        while expr_work.has(Integral):
            leaf_integrals = [
                integral
                for integral in expr_work.atoms(Integral)
                if not integral.function.has(Integral)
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
                    inner_integral.free_symbols - integration_vars, key=lambda symbol: symbol.name
                )

                nested_texpr = self.torchify(
                    inner_integral,
                    params=param_symbols,
                    change_of_variables_method=change_of_variables_method,
                    cov_eps=cov_eps,
                )
                nested_name = f"_nested_definite_integral_{counter}"
                counter += 1
                logger.debug("replacing nested integral {} by {}", inner_integral, nested_name)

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
        """Rewrite prefactor * Integral(...) as Integral(prefactor*integrand, ...)."""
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
        """Return the Integral carried by expr, or None."""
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
        cov_eps: Optional[float] = None,
    ):
        """Compile a SymPy Expr, Integral, or Eq into a TorchExpr or PyTorch callable.

        Examples
        --------
        >>> import sympy as sp
        >>> from torchsympy import TorchSymPy
        >>> x = sp.Symbol("x", real=True)
        >>> texpr = TorchSymPy().torchify(sp.Integral(1 / (1 + x**2), (x, -sp.oo, sp.oo)))
        >>> texpr.dim, texpr.n_params
        (1, 0)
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
                raise ValueError(f"Expected definite limits (var, lower, upper); got {limit}")
        limit_map = {limit[0]: (limit[1], limit[2]) for limit in limits}
        missing = [v for v in variables if v not in limit_map]
        if missing:
            raise ValueError(f"No integration limits given for {missing}")

        explicit_cov_eps = cov_eps is not None
        eff_cov_eps = 1e-7 if cov_eps is None else float(cov_eps)

        new_vars: List[Symbol] = []
        domain: List[List[float]] = []
        raw_domain: List[Tuple[float, float, bool, bool]] = []
        cov_metadata: List[Dict[str, Any]] = []
        substitutions: List[Tuple[Symbol, Any]] = []
        jacobian = Integer(1)

        for variable in variables:
            lower, upper = limit_map[variable]
            new_var, mapped_expr, jacobian_expr, domain_entry, raw_entry, meta_entry = self._transform_limit_with_method(
                variable,
                lower,
                upper,
                change_of_variables_method=change_of_variables_method,
                eps=eff_cov_eps,
            )
            new_vars.append(new_var)
            domain.append(domain_entry)
            raw_domain.append(raw_entry)
            cov_metadata.append(meta_entry)
            if new_var != variable:
                substitutions.append((variable, mapped_expr))
            jacobian = jacobian * jacobian_expr

        # substitute innermost limit first so symbolic outer bounds are mapped
        expr_work = base_expr * jacobian
        for variable, mapped_expr in substitutions:
            expr_work = expr_work.subs(variable, mapped_expr)

        if params is None:
            params = sorted(expr_work.free_symbols - set(new_vars), key=lambda s: s.name)
        else:
            params = list(params)

        arglist = tuple(new_vars) + tuple(params)
        func = self._lambdify(arglist, expr_work, modules, cacheable=cacheable)
        logger.debug("torchified {} with dim={} n_params={}", integral or expr, len(new_vars), len(params))

        return TorchExpr(
            func=func,
            domain=domain,
            dim=len(new_vars),
            n_params=len(params),
            sympy_integrand=expr_work,
            sympy_integral=integral,
            variables=new_vars,
            raw_domain=raw_domain,
            explicit_cov_eps=explicit_cov_eps,
            cov_metadata=cov_metadata,
        )

    def torchify_callable(
        self, integrand: Callable, domain: List[List[float]], n_params: int = 0
    ) -> TorchExpr:
        """Wrap a hand-written PyTorch callable directly into a TorchExpr."""
        if not callable(integrand):
            raise TypeError("integrand must be callable")
        if n_params < 0:
            raise ValueError(f"n_params must be non-negative; got {n_params}")
        domain = [[float(a), float(b)] for a, b in domain]
        if not domain:
            raise ValueError("domain must contain at least one [a, b] pair")

        return TorchExpr(
            func=integrand,
            domain=domain,
            dim=len(domain),
            n_params=n_params,
            sympy_integrand=None,
            sympy_integral=None,
            variables=None,
        )

    @staticmethod
    def _split_params_for_lambdify(params_values, n_params: int) -> List[Any]:
        """Return one parameter entry per symbolic parameter."""
        if params_values is None:
            return []
        if torch.is_tensor(params_values) or isinstance(params_values, np.ndarray):
            tensor = torch.as_tensor(params_values)
            if tensor.ndim > 0 and tensor.shape[-1] == n_params:
                return [tensor[..., index] for index in range(n_params)]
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
        n_gauss: int = 7,
        *,
        device: torch.device,
        dtype: torch.dtype,
        max_values: Optional[int] = None,
        budget_elems: Optional[int] = None,
    ) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, int]:
        """Composite (G_n, K_{2n+1}) across uniform panels on [lower, upper] preserving autograd."""
        n_p = int(n_panels)
        n_g = int(n_gauss)
        n_gk = 2 * n_g + 1
        total_nodes = n_p * n_gk
        _, flat_nodes, p_wk, p_wg = _cached_uniform_gk_panels(
            float(lower), float(upper), n_p, n_g, device, dtype
        )
        n_values = int(param_columns[0].numel()) if param_columns else 1
        elem_cap = elements_budget(device, dtype) if budget_elems is None else int(budget_elems)
        budget = max(1, elem_cap // max(1, total_nodes))
        if max_values is not None:
            budget = max(1, min(budget, int(max_values)))

        span_ref = max(abs(float(upper) - float(lower)), 1e-12)

        def evaluate(start: int, stop: int) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
            nb = stop - start
            args = [column[start:stop].unsqueeze(0) for column in param_columns]
            vals = func(flat_nodes, *args)
            vals = _broadcast_values(
                vals, (total_nodes, nb), device=device, dtype=dtype
            ).reshape(n_p, n_gk, nb)
            wk_b = p_wk.to(vals.dtype).unsqueeze(1)
            panel_k = torch.bmm(wk_b, vals).squeeze(1)
            ik_sub = panel_k.sum(dim=0)
            with torch.no_grad():
                vals_det = vals.detach()
                wg_b = p_wg.to(vals_det.dtype).unsqueeze(1)
                panel_g = torch.bmm(wg_b, vals_det).squeeze(1)
                err_sub = torch.abs(panel_k.detach() - panel_g).to(dtype).sum(dim=0)
                ik_abs = torch.abs(ik_sub.detach()).to(dtype)
                # compute l1 scale only when cancellation makes integral near zero
                if float(torch.max(ik_abs).item()) < 1e-4 * span_ref:
                    l1_sub = torch.bmm(
                        p_wk.abs().unsqueeze(1), vals_det.abs()
                    ).squeeze(1).sum(dim=0).to(dtype)
                else:
                    l1_sub = ik_abs
            return ik_sub, err_sub, l1_sub

        pieces = _chunked_with_oom_retry(
            n_values,
            budget,
            evaluate,
            label=f"separable 1D Gauss-Kronrod quadrature with {total_nodes} nodes",
            device=device,
        )
        ik_all = torch.cat([piece[0] for piece in pieces], dim=0)
        err_all = torch.cat([piece[1] for piece in pieces], dim=0)
        l1_all = torch.cat([piece[2] for piece in pieces], dim=0)
        return ik_all, err_all, l1_all, total_nodes * n_values

    def _estimate_1d_nyquist_nodes(
        self,
        phase_exprs: Sequence[Any],
        variable: Symbol,
        lower: float,
        upper: float,
        used_symbols: Sequence[Symbol],
        param_columns: Sequence[torch.Tensor],
        *,
        device: torch.device,
        dtype: torch.dtype,
    ) -> int:
        if not self.nyquist_guard or not phase_exprs:
            return 15
        v_probe = torch.linspace(float(lower), float(upper), 33, device=device, dtype=dtype)
        if param_columns:
            n_p = int(param_columns[0].numel())
            if n_p <= 64:
                p_sub = [col.reshape(1, -1) for col in param_columns]
            else:
                idx = torch.linspace(0, n_p - 1, 64, device=device).long()
                p_sub = [col[idx].reshape(1, -1) for col in param_columns]
        else:
            p_sub = []
        max_grad = 0.0
        with torch.no_grad():
            for phi in phase_exprs:
                dphi = diff(phi, variable)
                if dphi == 0:
                    continue
                try:
                    fn = self._lambdify(
                        (variable, *used_symbols), dphi, self._default_modules(), cacheable=True
                    )
                    vals = fn(v_probe.unsqueeze(1), *p_sub)
                    if not torch.is_tensor(vals):
                        vals = torch.as_tensor(vals, device=device, dtype=dtype)
                    clean = torch.nan_to_num(vals.abs(), nan=0.0, posinf=0.0, neginf=0.0)
                    max_grad = max(max_grad, float(clean.max().item()))
                except Exception:
                    continue
        cycles = max_grad * abs(float(upper) - float(lower)) / (2.0 * math.pi)
        # 2 cycles per 15-node G7-K15 panel gives >= 7.5irrational nodes/cycle
        nyquist_panels = max(1, int(math.ceil(cycles / 2.0)))
        return 15 * nyquist_panels

    @staticmethod
    def _sample_1d_probe_args(
        param_columns: Sequence[torch.Tensor], device: torch.device
    ) -> Tuple[List[torch.Tensor], int]:
        """Select up to 16 evenly spaced parameter entries for lightweight probe scans."""
        n_values = int(param_columns[0].numel()) if param_columns else 1
        sample_b = min(n_values, 16)
        sample_idx = (
            torch.linspace(0, n_values - 1, sample_b, device=device).long()
            if n_values > 0
            else torch.zeros(1, device=device, dtype=torch.long)
        )
        return [col[sample_idx].unsqueeze(0) for col in param_columns], sample_b

    @staticmethod
    def _probe_1d_sign_flip_panels(
        func: Callable,
        lower: float,
        upper: float,
        sample_args: Sequence[torch.Tensor],
        sample_b: int,
        *,
        device: torch.device,
        dtype: torch.dtype,
    ) -> Tuple[int, int]:
        """Run a 64-point Golden-ratio sign-flip scan to catch unannounced oscillations."""
        n_probe = 64
        with torch.no_grad():
            pts_p = _golden_quasi_uniform_points(
                float(lower), float(upper), n_probe, device=device, dtype=dtype
            )
            vals_p = _broadcast_values(
                func(pts_p.unsqueeze(1), *sample_args),
                (n_probe, sample_b),
                device=device,
                dtype=dtype,
            )
            flips = _count_sign_flips(vals_p)
        return int(math.ceil(0.25 * flips)), n_probe * sample_b

    def _run_coprime_panel_check(
        self,
        func: Callable,
        lower: float,
        upper: float,
        param_columns: Sequence[torch.Tensor],
        value: torch.Tensor,
        n_panels: int,
        n_gauss: int,
        *,
        device: torch.device,
        dtype: torch.dtype,
        max_values: Optional[int],
        budget_elems: int,
    ) -> Tuple[torch.Tensor, int]:
        """Cross-check value against an odd coprime panel count to break dyadic aliasing."""
        q_panels = max(1, int(round(n_panels * 0.70710678))) | 1
        probe_val, probe_gk, _, probe_ev = self._quadrature_1d_gk(
            func,
            lower,
            upper,
            param_columns,
            q_panels,
            n_gauss,
            device=device,
            dtype=dtype,
            max_values=max_values,
            budget_elems=budget_elems,
        )
        probe_diff = torch.maximum(
            probe_gk, torch.abs(value.detach() - probe_val.detach()).to(dtype)
        )
        return probe_diff, probe_ev

    def _quadrature_1d_refined(
        self,
        func,
        lower,
        upper,
        param_columns,
        *,
        device,
        dtype,
        label,
        max_values=None,
        min_nyquist_nodes: int = 15,
        strict: bool = False,
    ) -> Tuple[torch.Tensor, ConvergenceReport]:
        """Adaptive 1D composite (G_7, K_{15}) refinement with Nyquist and Golden-ratio guards."""
        n_gauss = 7
        n_gk = 2 * n_gauss + 1
        max_panels = max(1, int(self.separable_max_nodes) // n_gk)
        nyquist_panels = max(1, int(math.ceil(int(min_nyquist_nodes) / n_gk)))
        nyquist_exceeded = int(min_nyquist_nodes) > int(self.separable_max_nodes)
        base_panels = max(
            1, int(math.ceil(max(n_gk, int(self.separable_start_nodes)) / n_gk))
        )

        width = abs(float(upper) - float(lower))
        span_abs = max(width, 1e-30)
        sample_args, sample_b = self._sample_1d_probe_args(param_columns, device)

        total_evals = 0
        if self.nyquist_guard and width > 0:
            flip_panels, probe_evals = self._probe_1d_sign_flip_panels(
                func, lower, upper, sample_args, sample_b, device=device, dtype=dtype
            )
            nyquist_panels = max(nyquist_panels, flip_panels)
            total_evals += probe_evals

        start_p = max(base_panels, nyquist_panels)
        n_panels = min(
            max_panels, 1 << max(0, int(math.ceil(math.log2(max(1, start_p)))))
        )

        try:
            eps_m = float(torch.finfo(_real_dtype(dtype) or torch.float64).eps)
        except (TypeError, ValueError):
            eps_m = 2.22e-16
        abs_noise_floor = 64.0 * eps_m * span_abs
        tol = _noise_limited_tol(self.separable_tol, dtype)
        budget_elems = elements_budget(device, dtype)
        previous: Optional[torch.Tensor] = None
        previous_rel: Optional[float] = None
        stalled = 0
        last_abs_err = float("inf")
        last_rel_err = float("inf")

        while True:
            n_nodes = n_panels * n_gk
            value, gk_err, l1_scale_vec, step_evals = self._quadrature_1d_gk(
                func,
                lower,
                upper,
                param_columns,
                n_panels,
                n_gauss,
                device=device,
                dtype=dtype,
                max_values=max_values,
                budget_elems=budget_elems,
            )
            total_evals += step_evals

            if n_panels <= 64 and width > 0:
                with torch.no_grad():
                    boundaries, _, _, _ = _cached_uniform_gk_panels(
                        float(lower), float(upper), n_panels, n_gauss, device, dtype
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
                    total_evals += extra_evals

            disc_err_vec = (
                torch.maximum(gk_err, torch.abs(value.detach() - previous.detach()).to(dtype))
                if previous is not None
                else gk_err
            )
            scale_t = torch.maximum(
                torch.max(torch.abs(value.detach())), torch.max(l1_scale_vec)
            )
            last_abs_err = float(torch.max(disc_err_vec).item())
            scale_f = max(float(scale_t.item()), abs_noise_floor / max(tol, 1e-30))
            last_rel_err = last_abs_err / max(scale_f, 1e-300)
            thresh_t = torch.clamp(tol * scale_t, min=abs_noise_floor)
            confirmed = previous is not None or bool(
                torch.max(disc_err_vec) <= 0.01 * thresh_t
            )

            if not nyquist_exceeded and confirmed and bool(torch.max(disc_err_vec) <= thresh_t):
                if not self.nyquist_guard:
                    probe_diff, probe_ev = self._run_coprime_panel_check(
                        func,
                        lower,
                        upper,
                        param_columns,
                        value,
                        n_panels,
                        n_gauss,
                        device=device,
                        dtype=dtype,
                        max_values=max_values,
                        budget_elems=budget_elems,
                    )
                    total_evals += probe_ev
                    if not bool(torch.max(probe_diff) <= 4.0 * thresh_t):
                        previous = value
                        previous_rel = last_rel_err
                        if n_panels < max_panels:
                            n_panels = min(max_panels, n_panels * 2)
                            continue
                    else:
                        disc_err_vec = torch.maximum(disc_err_vec, probe_diff)
                        last_abs_err = float(torch.max(disc_err_vec).item())
                        last_rel_err = last_abs_err / max(scale_f, 1e-300)

                if not nyquist_exceeded and bool(torch.max(disc_err_vec) <= 4.0 * thresh_t):
                    logger.debug(
                        "separable Gauss-Kronrod quadrature over {} converged with {} nodes",
                        label,
                        n_nodes,
                    )
                    return value, ConvergenceReport(
                        converged=True,
                        status="converged",
                        error_estimate=last_abs_err,
                        rel_error_estimate=last_rel_err,
                        n_nodes=n_nodes,
                        method="separable",
                        error_tensor=disc_err_vec,
                        n_evaluations=total_evals,
                        strategy="separable",
                    )

            if _is_precision_stalled(last_rel_err, previous_rel, eps_m):
                stalled += 1
                if stalled >= 2:
                    _emit_convergence_warning(
                        f"separable quadrature over {label} reached floating-point "
                        f"precision floor at {n_nodes} nodes (relative change "
                        f"{last_rel_err:.2e}, tolerance {tol:.2e}); stopping the "
                        "refinement - use dtype=torch.float64 or higher node ceiling",
                        strict=strict,
                        warn=self.warn_on_nonconvergence,
                    )
                    return value, ConvergenceReport(
                        converged=False,
                        status="precision_stalled",
                        error_estimate=last_abs_err,
                        rel_error_estimate=last_rel_err,
                        n_nodes=n_nodes,
                        method="separable",
                        error_tensor=disc_err_vec,
                        n_evaluations=total_evals,
                        strategy="separable",
                    )
            else:
                stalled = 0
            previous_rel = last_rel_err

            if n_panels >= max_panels:
                reason = (
                    f"estimated Nyquist requirement ({min_nyquist_nodes} nodes) exceeds separable_max_nodes ({self.separable_max_nodes})"
                    if nyquist_exceeded
                    else f"still changing at {n_nodes} nodes per axis (separable_max_nodes)"
                )
                _emit_convergence_warning(
                    f"separable quadrature over {label} {reason}; the result may be under-resolved",
                    strict=strict,
                    warn=self.warn_on_nonconvergence,
                )
                return value, ConvergenceReport(
                    converged=False,
                    status="max_nodes",
                    error_estimate=last_abs_err,
                    rel_error_estimate=last_rel_err,
                    n_nodes=n_nodes,
                    method="separable",
                    error_tensor=disc_err_vec,
                    n_evaluations=total_evals,
                    strategy="separable",
                )

            previous = value
            n_panels = min(max_panels, n_panels * 2)

    def _evaluate_separable_integral(
        self,
        integral,
        free_symbols,
        params_list,
        *,
        dtype=None,
        device=None,
        chunk_size_params=None,
        strict: bool = False,
        **unused_solver_kwargs,
    ):
        """Evaluate ``integral`` as a product of refined 1D integrals.

        Returns ``None`` when the integrand is not separable (or the parameters
        are not plain real tensors), so that the caller can fall back to the
        tensor-product solvers.

        Examples
        --------
        >>> import sympy as sp
        >>> x, y = sp.symbols("x y", real=True)
        >>> lt = TorchSymPy()
        >>> val = lt._evaluate_separable_integral(
        ...     sp.Integral(sp.sin(x + y), (x, 0, sp.pi / 2), (y, 0, sp.pi / 2)), [], []
        ... )
        >>> round(float(val), 10)
        2.0
        """
        if not getattr(self, "separable_integration", True):
            return None
        plan = _separable_plan(integral)
        if plan is None:
            return None

        max_values = _explicit_chunk_size(chunk_size_params)
        device, compute_dtype, _ = _resolve_refined_device_dtype(device, dtype)

        tensors: Dict[Symbol, torch.Tensor] = {}
        for symbol, value in zip(free_symbols, params_list):
            tensor = value if torch.is_tensor(value) else torch.as_tensor(np.asarray(value))
            if torch.is_complex(tensor):
                return None
            tensors[symbol] = tensor.to(device=device, dtype=compute_dtype)

        shapes = [tuple(tensor.shape) for tensor in tensors.values() if tensor.ndim > 0]
        batch_shape = tuple(torch.broadcast_shapes(*shapes)) if shapes else ()
        n_values = int(np.prod(batch_shape)) if batch_shape else 1
        flat = {
            symbol: torch.broadcast_to(tensor, batch_shape).reshape(-1)
            if batch_shape
            else tensor.reshape(1)
            for symbol, tensor in tensors.items()
        }

        def lambdified(expression, arguments):
            return self._lambdify(
                tuple(arguments), expression, self._default_modules(), cacheable=True
            )

        total = torch.ones(1, device=device, dtype=compute_dtype)
        factor_reports: List[ConvergenceReport] = []
        factor_vals: List[torch.Tensor] = []
        factor_errs: List[torch.Tensor] = []
        for factor in plan.factors:
            used = sorted(
                (factor.amplitude.free_symbols | factor.phase.free_symbols) - {factor.variable},
                key=lambda symbol: symbol.name,
            )
            if any(symbol not in flat for symbol in used):
                return None

            integrand = factor.amplitude
            if factor.phase != 0:
                integrand = integrand * sympy_exp(sympy_I * factor.phase)
            func = lambdified(integrand, (factor.variable, *used))

            if used:
                stacked = torch.stack([flat[symbol] for symbol in used], dim=1)
                _, inverse = torch.unique(stacked.detach(), dim=0, return_inverse=True)
                n_uniq = int(inverse.max().item()) + 1 if inverse.numel() else 0
                rep_idx = torch.empty(n_uniq, dtype=torch.long, device=device)
                rep_idx[inverse] = torch.arange(inverse.shape[0], device=device)
                unique = stacked[rep_idx]
                columns = [unique[:, index].contiguous() for index in range(len(used))]
            else:
                columns, inverse = [], None

            phase_candidates = []
            if factor.phase != 0:
                phase_candidates.append(factor.phase)
            phase_candidates.extend(_extract_oscillatory_phases(factor.amplitude, [factor.variable]))
            min_nyq = self._estimate_1d_nyquist_nodes(
                phase_candidates,
                factor.variable,
                factor.lower,
                factor.upper,
                used,
                columns,
                device=device,
                dtype=compute_dtype,
            )

            value, f_report = self._quadrature_1d_refined(
                func,
                factor.lower,
                factor.upper,
                columns,
                device=device,
                dtype=compute_dtype,
                label=factor.variable,
                max_values=max_values,
                min_nyquist_nodes=min_nyq,
                strict=strict,
            )
            factor_reports.append(f_report)
            if inverse is not None:
                value = value[inverse]
                f_err_vec = (
                    f_report.error_tensor[inverse]
                    if f_report.error_tensor is not None
                    else torch.full((value.shape[0],), f_report.error_estimate, device=device, dtype=compute_dtype)
                )
            else:
                f_err_vec = (
                    f_report.error_tensor
                    if f_report.error_tensor is not None
                    else torch.full((1,), f_report.error_estimate, device=device, dtype=compute_dtype)
                )
            factor_vals.append(value)
            factor_errs.append(f_err_vec.to(compute_dtype))
            total = total * value

        return self._finalize_separable_result(
            integral,
            plan,
            total,
            factor_vals,
            factor_errs,
            factor_reports,
            flat,
            lambdified,
            n_values=n_values,
            batch_shape=batch_shape,
            device=device,
            compute_dtype=compute_dtype,
        )

    # ------------------------------------------------------------------
    # Fast Path 2: Shift-invariant (convolution) cumulative GK panels
    # ------------------------------------------------------------------
    @staticmethod
    def _propagate_product_error(
        factor_vals: Sequence[torch.Tensor],
        factor_errs: Sequence[torch.Tensor],
        *,
        device: torch.device,
        dtype: torch.dtype,
    ) -> torch.Tensor:
        """Propagate first-order absolute error across a product of 1D integral factors."""
        prod_err = torch.zeros(1, device=device, dtype=dtype)
        for i_f, err_f in enumerate(factor_errs):
            other_mag = torch.ones(1, device=device, dtype=dtype)
            for j_f, val_f in enumerate(factor_vals):
                if j_f != i_f:
                    other_mag = other_mag * torch.abs(val_f)
            prod_err = prod_err + err_f * other_mag
        return prod_err

    @staticmethod
    def _project_separable_result(
        total: torch.Tensor, trig: Optional[str], outer: Optional[str]
    ) -> torch.Tensor:
        """Project complex separable product onto cos/sin and outer re/im components."""
        if trig == "cos":
            total = total.real if torch.is_complex(total) else total
        elif trig == "sin":
            total = total.imag if torch.is_complex(total) else torch.zeros_like(total)
        if outer == "re":
            total = total.real if torch.is_complex(total) else total
        elif outer == "im":
            total = total.imag if torch.is_complex(total) else torch.zeros_like(total)
        return total

    def _finalize_separable_result(
        self,
        integral: Integral,
        plan: _SeparablePlan,
        total: torch.Tensor,
        factor_vals: Sequence[torch.Tensor],
        factor_errs: Sequence[torch.Tensor],
        factor_reports: Sequence[ConvergenceReport],
        flat: Dict[Symbol, torch.Tensor],
        lambdified: Callable,
        *,
        n_values: int,
        batch_shape: Tuple[int, ...],
        device: torch.device,
        compute_dtype: torch.dtype,
    ) -> Optional[torch.Tensor]:
        """Scale separable product by constant coefficient, record report, and project."""
        prod_err_t = self._propagate_product_error(
            factor_vals, factor_errs, device=device, dtype=compute_dtype
        )
        coefficient = plan.coeff
        if plan.const_phase != 0:
            coefficient = coefficient * sympy_exp(sympy_I * plan.const_phase)
        if coefficient != 1:
            used = sorted(coefficient.free_symbols, key=lambda symbol: symbol.name)
            if any(symbol not in flat for symbol in used):
                return None
            c_val = lambdified(coefficient, tuple(used))(*[flat[symbol] for symbol in used])
            if not torch.is_tensor(c_val):
                c_val = torch.as_tensor(c_val, device=device)
            total = total * c_val
            prod_err_t = prod_err_t * torch.abs(c_val).to(compute_dtype)

        if factor_reports:
            all_conv = all(r.converged for r in factor_reports)
            worst_status = next((r.status for r in factor_reports if not r.converged), "converged")
            max_rel = max(r.rel_error_estimate for r in factor_reports)
            err_bcast = torch.broadcast_to(prod_err_t.reshape(-1), (n_values,)).reshape(batch_shape)
            max_abs_err = float(torch.max(err_bcast).item()) if err_bcast.numel() else 0.0
            self.last_diagnostics.append(
                ConvergenceReport(
                    converged=all_conv,
                    status=worst_status,
                    error_estimate=max_abs_err,
                    rel_error_estimate=max_rel,
                    n_nodes=max(r.n_nodes for r in factor_reports),
                    method="separable",
                    error_tensor=err_bcast,
                    n_evaluations=sum(
                        r.n_evaluations for r in factor_reports if r.n_evaluations is not None
                    ),
                    strategy="separable",
                )
            )

        total = self._project_separable_result(total, plan.trig, plan.outer)
        logger.debug(
            "evaluated {} as {} separable 1D integrals", integral, len(plan.factors)
        )
        return torch.broadcast_to(total.reshape(-1), (n_values,)).reshape(batch_shape)

    @staticmethod
    def _shift_invariant_pass_1d(
        func,
        nodes_u: torch.Tensor,
        wk_u: torch.Tensor,
        wg_u: torch.Tensor,
        bounds_indices: Tuple[torch.Tensor, torch.Tensor],
        scalars: Sequence[torch.Tensor],
        *,
        n_gk: int,
        elem_cap: int,
        device: torch.device,
        dtype: torch.dtype,
        max_values: Optional[int],
    ) -> Tuple[torch.Tensor, torch.Tensor, int]:
        """Evaluate 1D cumulative (G_n, K_{2n+1}) panel differences."""
        n_panels = nodes_u.shape[0]
        budget = max(1, elem_cap // max(1, n_gk))
        if max_values is not None:
            budget = max(1, min(budget, int(max_values)))

        def evaluate_1d(start: int, stop: int) -> Tuple[torch.Tensor, torch.Tensor]:
            nb = stop - start
            vals = _broadcast_values(
                func(nodes_u[start:stop].reshape(-1), *scalars),
                (nb * n_gk,),
                device=device,
                dtype=dtype,
            ).reshape(nb, n_gk)
            pk = (wk_u[start:stop].to(vals.dtype) * vals).sum(dim=1)
            with torch.no_grad():
                vals_det = vals.detach()
                pg = (wg_u[start:stop].to(vals_det.dtype) * vals_det).sum(dim=1)
                perr = torch.abs(pk.detach() - pg).to(dtype)
            return pk, perr

        pieces = _chunked_with_oom_retry(
            n_panels,
            budget,
            evaluate_1d,
            label=f"shift-invariant 1D GK panel rule with {n_gk} nodes",
            device=device,
        )
        panels_k = torch.cat([p[0] for p in pieces], dim=0)
        panels_err = torch.cat([p[1] for p in pieces], dim=0)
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
    def _contract_2d_gk_tile(
        func,
        u_nodes: torch.Tensor,
        v_nodes_sub: torch.Tensor,
        wk_u: torch.Tensor,
        wg_u: torch.Tensor,
        wk_v_sub: torch.Tensor,
        wg_v_sub: torch.Tensor,
        scalars: Sequence[torch.Tensor],
        *,
        n_u: int,
        n_v_panels: int,
        n_gk: int,
        device: torch.device,
        dtype: torch.dtype,
    ) -> Tuple[torch.Tensor, torch.Tensor]:
        """Evaluate and contract one (u_strip, v_strip) 2D GK tile into (n_u, n_v_panels)."""
        vals = _broadcast_values(
            func(u_nodes.unsqueeze(1), v_nodes_sub.unsqueeze(0), *scalars),
            (n_u * n_gk, n_v_panels * n_gk),
            device=device,
            dtype=dtype,
        ).reshape(n_u, n_gk, n_v_panels * n_gk)
        sk = torch.bmm(wk_u.to(vals.dtype).unsqueeze(1), vals).reshape(
            n_u, n_v_panels, n_gk
        )
        pk = torch.einsum("stq,tq->st", sk, wk_v_sub.to(sk.dtype))
        with torch.no_grad():
            vals_det = vals.detach()
            sg = torch.bmm(wg_u.to(vals_det.dtype).unsqueeze(1), vals_det).reshape(
                n_u, n_v_panels, n_gk
            )
            pg = torch.einsum("stq,tq->st", sg, wg_v_sub.to(sg.dtype))
            perr = torch.abs(pk.detach() - pg).to(dtype)
        return pk, perr

    @staticmethod
    def _shift_invariant_pass_2d(
        func,
        nodes: Sequence[torch.Tensor],
        wk_list: Sequence[torch.Tensor],
        wg_list: Sequence[torch.Tensor],
        indices,
        scalars: Sequence[torch.Tensor],
        *,
        n_gk: int,
        elem_cap: int,
        device: torch.device,
        dtype: torch.dtype,
        max_values: Optional[int],
    ) -> Tuple[torch.Tensor, torch.Tensor, int]:
        """Evaluate 2D cumulative (G_n, K_{2n+1}) panel differences via fused tile contraction."""
        n_panels_u, n_panels_v = nodes[0].shape[0], nodes[1].shape[0]
        n_v = n_panels_v * n_gk
        v_nodes_full = nodes[1].reshape(-1)
        wk_v_full, wg_v_full = wk_list[1], wg_list[1]
        # choose u-strip size so each 2D tile stays inside memory budget
        budget = max(1, elem_cap // max(1, n_v * n_gk))
        if max_values is not None:
            budget = max(1, min(budget, int(max_values)))

        def evaluate_2d(start: int, stop: int) -> Tuple[torch.Tensor, torch.Tensor]:
            n_u = stop - start
            u_nodes = nodes[0][start:stop].reshape(-1)
            wk_u, wg_u = wk_list[0][start:stop], wg_list[0][start:stop]
            vp_step = max(1, elem_cap // max(1, n_u * n_gk * n_gk))
            if vp_step >= n_panels_v:
                return TorchSymPy._contract_2d_gk_tile(
                    func, u_nodes, v_nodes_full, wk_u, wg_u, wk_v_full, wg_v_full, scalars,
                    n_u=n_u, n_v_panels=n_panels_v, n_gk=n_gk, device=device, dtype=dtype,
                )
            pk_parts: List[torch.Tensor] = []
            err_parts: List[torch.Tensor] = []
            for vps in range(0, n_panels_v, vp_step):
                vpe = min(n_panels_v, vps + vp_step)
                pk_sub, err_sub = TorchSymPy._contract_2d_gk_tile(
                    func,
                    u_nodes,
                    v_nodes_full[vps * n_gk : vpe * n_gk],
                    wk_u,
                    wg_u,
                    wk_v_full[vps:vpe],
                    wg_v_full[vps:vpe],
                    scalars,
                    n_u=n_u,
                    n_v_panels=vpe - vps,
                    n_gk=n_gk,
                    device=device,
                    dtype=dtype,
                )
                pk_parts.append(pk_sub)
                err_parts.append(err_sub)
            return torch.cat(pk_parts, dim=1), torch.cat(err_parts, dim=1)

        strips = _chunked_with_oom_retry(
            n_panels_u,
            budget,
            evaluate_2d,
            label=f"shift-invariant 2D GK panel rule with {n_gk} nodes",
            device=device,
        )
        panels_k = torch.cat([s[0] for s in strips], dim=0)
        panels_err = torch.cat([s[1] for s in strips], dim=0)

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
        boundaries,
        indices,
        scalars,
        *,
        n_gauss: int,
        device: torch.device,
        dtype: torch.dtype,
        max_values: Optional[int] = None,
        budget_elems: Optional[int] = None,
    ) -> Tuple[torch.Tensor, torch.Tensor, int]:
        """Dispatch 1D or 2D cumulative (G_n, K_{2n+1}) panel evaluation."""
        nodes, wk_list, wg_list = [], [], []
        for boundary in boundaries:
            ax_nodes, ax_wk, ax_wg = _panel_gk_nodes_weights(boundary, int(n_gauss))
            nodes.append(ax_nodes)
            wk_list.append(ax_wk)
            wg_list.append(ax_wg)
        n_gk = 2 * int(n_gauss) + 1
        elem_cap = elements_budget(device, dtype) if budget_elems is None else int(budget_elems)
        if len(boundaries) == 1:
            return TorchSymPy._shift_invariant_pass_1d(
                func, nodes[0], wk_list[0], wg_list[0], indices[0], scalars,
                n_gk=n_gk, elem_cap=elem_cap, device=device, dtype=dtype, max_values=max_values,
            )
        return TorchSymPy._shift_invariant_pass_2d(
            func, nodes, wk_list, wg_list, indices, scalars,
            n_gk=n_gk, elem_cap=elem_cap, device=device, dtype=dtype, max_values=max_values,
        )

    def _estimate_panel_cycles(
        self,
        kernel_expr: Any,
        coordinates: Sequence[Symbol],
        extra_symbols: Sequence[Symbol],
        boundaries: Sequence[torch.Tensor],
        scalars: Sequence[torch.Tensor],
        *,
        device: torch.device,
        dtype: torch.dtype,
    ) -> Tuple[List[torch.Tensor], float]:
        """Return per-panel symbolic oscillation cycle counts for each axis and their maximum."""
        per_axis = [
            torch.zeros(max(0, int(b.numel()) - 1), device=device, dtype=dtype)
            for b in boundaries
        ]
        if not self.nyquist_guard:
            return per_axis, 0.0
        phases = _extract_oscillatory_phases(kernel_expr, coordinates)
        if not phases:
            return per_axis, 0.0
        max_cycles = 0.0
        with torch.no_grad():
            for axis_idx, coord in enumerate(coordinates):
                b = boundaries[axis_idx].detach()
                lo, hi = b[:-1], b[1:]
                mids = 0.5 * (lo + hi)
                widths = (hi - lo).abs()
                pts_self = torch.stack([lo, mids, hi], dim=1)
                other_probes = []
                for j, b_other in enumerate(boundaries):
                    if j == axis_idx:
                        continue
                    b_min, b_max = float(b_other[0].item()), float(b_other[-1].item())
                    zero_clamped = min(max(0.0, b_min), b_max)
                    other_probes.append(
                        torch.tensor([b_min, zero_clamped, b_max], device=device, dtype=dtype)
                    )
                axis_cyc = per_axis[axis_idx]
                for phi in phases:
                    dphi = diff(phi, coord)
                    if dphi == 0:
                        continue
                    try:
                        fn = self._lambdify(
                            tuple(list(coordinates) + list(extra_symbols)),
                            dphi,
                            self._default_modules(),
                            cacheable=True,
                        )
                        if len(coordinates) == 1:
                            vals = fn(pts_self, *scalars)
                            if not torch.is_tensor(vals):
                                vals = torch.as_tensor(vals, device=device, dtype=dtype)
                            clean = torch.nan_to_num(vals.abs(), nan=0.0, posinf=0.0, neginf=0.0)
                            grad_panel = clean.max(dim=1).values
                        else:
                            other_t = other_probes[0].view(1, 1, -1)
                            self_t = pts_self.unsqueeze(-1)
                            args_2d = [self_t, other_t] if axis_idx == 0 else [other_t, self_t]
                            vals = fn(*args_2d, *scalars)
                            if not torch.is_tensor(vals):
                                vals = torch.as_tensor(vals, device=device, dtype=dtype)
                            clean = torch.nan_to_num(vals.abs(), nan=0.0, posinf=0.0, neginf=0.0)
                            clean = torch.broadcast_to(clean, (pts_self.shape[0], 3, 3))
                            grad_panel = clean.amax(dim=(1, 2))
                        cycles_panel = grad_panel * widths / (2.0 * math.pi)
                        axis_cyc = torch.maximum(axis_cyc, cycles_panel.to(dtype))
                    except Exception:
                        continue
                per_axis[axis_idx] = axis_cyc
                if axis_cyc.numel():
                    max_cycles = max(max_cycles, float(axis_cyc.max().item()))
        return per_axis, max_cycles

    def _estimate_panel_nyquist_nodes(
        self,
        kernel_expr: Any,
        coordinates: Sequence[Symbol],
        extra_symbols: Sequence[Symbol],
        boundaries: Sequence[torch.Tensor],
        scalars: Sequence[torch.Tensor],
        *,
        device: torch.device,
        dtype: torch.dtype,
    ) -> int:
        """Return minimum power-of-2 node count per panel from symbolic phase derivatives."""
        _, max_cycles = self._estimate_panel_cycles(
            kernel_expr, coordinates, extra_symbols, boundaries, scalars, device=device, dtype=dtype
        )
        if max_cycles <= 0.0:
            return 2
        needed = max(8, int(math.ceil(4.0 * max_cycles + 6.0)))
        return 1 << (needed - 1).bit_length()

    @staticmethod
    def _subdivide_panels_by_splits_torch(
        axis_boundaries: torch.Tensor,
        lower_idx: torch.Tensor,
        upper_idx: torch.Tensor,
        splits: torch.Tensor,
    ) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Subdivide panels according to per-panel integer splits without detaching gradients.

        Examples
        --------
        >>> b = torch.tensor([0.0, 1.0, 2.0], dtype=torch.float64)
        >>> lo, hi = torch.tensor([0]), torch.tensor([2])
        >>> ref_b, ref_lo, ref_hi = TorchSymPy._subdivide_panels_by_splits_torch(
        ...     b, lo, hi, torch.tensor([1, 2])
        ... )
        >>> ref_b.tolist(), ref_lo.item(), ref_hi.item()
        ([0.0, 1.0, 1.5, 2.0], 0, 3)
        """
        if not splits.numel() or bool(torch.all(splits <= 1)):
            return axis_boundaries, lower_idx, upper_idx
        splits = torch.clamp(splits.to(device=axis_boundaries.device, dtype=torch.long), min=1)
        offsets = torch.cat(
            [
                torch.zeros(1, device=axis_boundaries.device, dtype=torch.long),
                torch.cumsum(splits, dim=0),
            ]
        )
        panel_id = torch.repeat_interleave(
            torch.arange(splits.numel(), device=axis_boundaries.device), splits
        )
        sub_idx = (
            torch.arange(int(offsets[-1].item()), device=axis_boundaries.device)
            - offsets[:-1][panel_id]
        )
        frac = sub_idx.to(axis_boundaries.dtype) / splits[panel_id].to(axis_boundaries.dtype)
        refined = torch.cat(
            [
                (1.0 - frac) * axis_boundaries[panel_id] + frac * axis_boundaries[panel_id + 1],
                axis_boundaries[-1:],
            ]
        )
        return refined, offsets[lower_idx], offsets[upper_idx]

    @staticmethod
    def _subdivide_wide_panels_torch(
        axis_boundaries: torch.Tensor,
        lower_idx: torch.Tensor,
        upper_idx: torch.Tensor,
        max_panel_width: float,
    ) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Subdivide panels wider than max_panel_width without detaching gradients."""
        widths_det = (axis_boundaries[1:] - axis_boundaries[:-1]).detach()
        if max_panel_width <= 0.0 or not widths_det.numel() or bool(torch.all(widths_det <= max_panel_width)):
            return axis_boundaries, lower_idx, upper_idx
        splits = torch.clamp(torch.ceil(widths_det / max_panel_width).to(torch.long), min=1)
        return TorchSymPy._subdivide_panels_by_splits_torch(
            axis_boundaries, lower_idx, upper_idx, splits
        )

    def _build_shift_invariant_panels_torch(
        self,
        plan: _ShiftInvariantPlan,
        flat: Dict[Symbol, torch.Tensor],
        n_values: int,
        func: Callable,
        coordinates: List[Symbol],
        extra: List[Symbol],
        scalars: List[torch.Tensor],
        *,
        device: torch.device,
        compute_dtype: torch.dtype,
    ) -> Optional[Tuple[List[torch.Tensor], List[Tuple[torch.Tensor, torch.Tensor]], int, float, int]]:
        """Construct differentiable corner panels with local cycle-adaptive subdivision."""
        boundaries: List[torch.Tensor] = []
        indices: List[Tuple[torch.Tensor, torch.Tensor]] = []
        orig_counts: List[int] = []
        n_panels = 1
        for axis in plan.axes:
            parameter = flat[axis.parameter]
            corners = torch.cat(
                [
                    axis.sign * parameter + axis.offset_lower,
                    axis.sign * parameter + axis.offset_upper,
                ]
            )
            scale_c = max(1.0, float(corners.detach().abs().max().item()) if corners.numel() else 1.0)
            step_c = SHIFT_INVARIANT_BREAKPOINT_TOL * scale_c
            sorted_corners, sort_idx = torch.sort(corners)
            is_new = torch.ones(sorted_corners.shape[0], dtype=torch.bool, device=device)
            if sorted_corners.shape[0] > 1:
                is_new[1:] = (sorted_corners[1:].detach() - sorted_corners[:-1].detach()) > step_c
            axis_boundaries = sorted_corners[is_new]
            if axis_boundaries.numel() < 2:
                return None
            p_cnt = int(axis_boundaries.numel()) - 1
            orig_counts.append(p_cnt)
            n_panels *= p_cnt
            boundaries.append(axis_boundaries.to(dtype=compute_dtype))
            group_sorted = torch.cumsum(is_new.to(torch.long), dim=0) - 1
            inverse_tensor = torch.empty_like(group_sorted)
            inverse_tensor[sort_idx] = group_sorted
            indices.append((inverse_tensor[:n_values], inverse_tensor[n_values:]))

        per_axis_cycles, max_cycles = self._estimate_panel_cycles(
            plan.kernel,
            coordinates,
            extra,
            boundaries,
            scalars,
            device=device,
            dtype=compute_dtype,
        )

        # adaptively subdivide only panels exceeding target cycle count for single-pass GK
        max_sub_splits = 1
        target_cycles = 2.0
        if max_cycles > target_cycles:
            new_bounds, new_idx, n_panels = [], [], 1
            max_cap_base = 1024 if len(boundaries) == 2 else 8192
            for ax_i, (rb, (low_i, high_i)) in enumerate(zip(boundaries, indices)):
                cyc_ax = per_axis_cycles[ax_i]
                orig_p = orig_counts[ax_i]
                axis_cap = max(orig_p, max_cap_base)
                t_cyc = target_cycles
                splits = torch.clamp(torch.ceil(cyc_ax / t_cyc).to(torch.long), min=1)
                total_p = int(splits.sum().item())
                if total_p > axis_cap and axis_cap > orig_p:
                    # relax target_cycles locally so total panels stay within axis_cap
                    extra_budget = max(1, axis_cap - orig_p)
                    excess = torch.clamp(cyc_ax / t_cyc - 1.0, min=0.0)
                    excess_sum = float(excess.sum().item())
                    if excess_sum > 0.0:
                        scale_e = extra_budget / excess_sum
                        splits = 1 + torch.floor(excess * scale_e).to(torch.long)
                max_sub_splits = max(max_sub_splits, int(splits.max().item()) if splits.numel() else 1)
                ref_b, ref_low, ref_high = self._subdivide_panels_by_splits_torch(
                    rb, low_i, high_i, splits
                )
                n_panels *= int(ref_b.numel()) - 1
                new_bounds.append(ref_b)
                new_idx.append((ref_low, ref_high))
            boundaries, indices = new_bounds, new_idx
            _, max_cycles = self._estimate_panel_cycles(
                plan.kernel,
                coordinates,
                extra,
                boundaries,
                scalars,
                device=device,
                dtype=compute_dtype,
            )
        elif max_cycles == 0.0 and self.nyquist_guard:
            # fallback 1d probe for kernels without explicit symbolic trig phases
            with torch.no_grad():
                mids = [0.5 * float((b[0] + b[-1]).item()) for b in boundaries]
                max_bound_panels = 512 if len(boundaries) == 2 else 4096
                n_probe = 1024
                new_bounds, new_idx, n_panels = [], [], 1
                for ax_i, (rb, (low_i, high_i)) in enumerate(zip(boundaries, indices)):
                    span = float((rb[-1] - rb[0]).item())
                    max_w = span
                    if span > 0.0:
                        line = torch.linspace(
                            float(rb[0].item()),
                            float(rb[-1].item()),
                            n_probe,
                            device=device,
                            dtype=compute_dtype,
                        )
                        probe_args = [
                            line if j == ax_i else torch.full_like(line, mids[j])
                            for j in range(len(boundaries))
                        ]
                        p_val = _broadcast_values(
                            func(*probe_args, *scalars),
                            (n_probe,),
                            device=device,
                            dtype=compute_dtype,
                        )
                        flips = _count_sign_flips(p_val.unsqueeze(1))
                        est_cycles = 0.5 * flips
                        if est_cycles > 2.0:
                            target_panels = min(max_bound_panels, int(math.ceil(est_cycles / 2.0)))
                            max_w = max(span / max_bound_panels, span / max(1, target_panels))
                    widths_det = (rb[1:] - rb[:-1]).detach()
                    if max_w < span and widths_det.numel():
                        splits = torch.clamp(torch.ceil(widths_det / max_w).to(torch.long), min=1)
                        max_sub_splits = max(max_sub_splits, int(splits.max().item()))
                        ref_b, ref_low, ref_high = self._subdivide_panels_by_splits_torch(
                            rb, low_i, high_i, splits
                        )
                    else:
                        ref_b, ref_low, ref_high = rb, low_i, high_i
                    n_panels *= int(ref_b.numel()) - 1
                    new_bounds.append(ref_b)
                    new_idx.append((ref_low, ref_high))
                boundaries, indices = new_bounds, new_idx

        return boundaries, indices, n_panels, max_cycles, max_sub_splits

    def _select_shift_invariant_start_gauss(
        self, max_cycles: float, max_sub_splits: int
    ) -> Tuple[int, int, int, bool]:
        """Choose starting and maximum Gauss orders plus Nyquist-ceiling status."""
        max_gauss = max(2, int(self.shift_invariant_max_nodes) // 2)
        needed_gk_nodes = (
            max(8, int(math.ceil(4.0 * max_cycles + 6.0))) if max_cycles > 0.0 else 0
        )
        nyquist_exceeded = needed_gk_nodes > int(self.shift_invariant_max_nodes)

        if self.nyquist_guard and max_cycles > 0.0:
            if max_cycles <= 0.65:
                nyq_gauss = 4
            elif max_cycles <= 2.2:
                nyq_gauss = 7
            elif max_cycles <= 3.6:
                nyq_gauss = 10
            else:
                nyq_gauss = min(max_gauss, max(10, int(math.ceil(2.5 * max_cycles + 3.0))))
        else:
            nyq_gauss = 4

        user_start_gauss = max(
            2, int(math.ceil(int(self.shift_invariant_start_nodes) / (2.0 * max(1, max_sub_splits))))
        )
        n_gauss = min(max_gauss, max(nyq_gauss, user_start_gauss))
        return n_gauss, max_gauss, needed_gk_nodes, nyquist_exceeded

    def _record_shift_invariant_report(
        self,
        value: torch.Tensor,
        err_tensor_flat: Optional[torch.Tensor],
        *,
        batch_shape: Tuple[int, ...],
        compute_dtype: torch.dtype,
        conv_ok: bool,
        conv_status: str,
        last_abs_err: float,
        last_rel_err: float,
        n_gauss: int,
        max_sub_splits: int,
        total_evals: int,
    ) -> torch.Tensor:
        """Shape shift-invariant output, append ConvergenceReport, and return value tensor."""
        shaped_val = value.reshape(batch_shape) if batch_shape else value.reshape(())
        shaped_err = (
            torch.zeros_like(shaped_val, dtype=compute_dtype)
            if err_tensor_flat is None
            else (
                err_tensor_flat.to(compute_dtype).reshape(batch_shape)
                if batch_shape
                else err_tensor_flat.to(compute_dtype).reshape(())
            )
        )
        effective_nodes = max(int(2 * n_gauss + 1), int(max_sub_splits) * int(2 * n_gauss + 1))
        self.last_diagnostics.append(
            ConvergenceReport(
                converged=conv_ok,
                status=conv_status,
                error_estimate=last_abs_err,
                rel_error_estimate=last_rel_err,
                n_nodes=effective_nodes,
                method="shift_invariant",
                error_tensor=shaped_err,
                n_evaluations=int(total_evals),
                strategy="shift-invariant",
            )
        )
        return shaped_val

    def _evaluate_shift_invariant_integral(
        self,
        integral,
        free_symbols,
        params_list,
        *,
        dtype=None,
        device=None,
        chunk_size_params=None,
        strict: bool = False,
        on_nonconvergence: Optional[str] = None,
        **unused_solver_kwargs,
    ):
        """Evaluate a shift-invariant convolution integral via adaptive-panel cumulative GK.

        Examples
        --------
        >>> import sympy as sp, torch
        >>> x0, X = sp.symbols("x0 X", real=True)
        >>> val = TorchSymPy()._evaluate_shift_invariant_integral(
        ...     sp.Integral(1 / (1 + (X - x0)**2), (x0, -1, 1)),
        ...     [X],
        ...     [torch.tensor([0.0], dtype=torch.float64)],
        ... )
        >>> round(float(val[0]), 6)
        1.570796
        """
        if not getattr(self, "shift_invariant_integration", True):
            return None
        plan = _shift_invariant_plan(integral, free_symbols)
        if plan is None:
            return None

        policy = _normalize_policy(
            on_nonconvergence if on_nonconvergence is not None else self.on_nonconvergence,
            strict=strict,
            warn=self.warn_on_nonconvergence,
        )
        max_values = _explicit_chunk_size(chunk_size_params)
        device, compute_dtype, _ = _resolve_refined_device_dtype(device, dtype)

        prepared = _prepare_real_param_batch(
            free_symbols, params_list, device=device, dtype=compute_dtype
        )
        if prepared is None:
            return None
        flat, batch_shape, n_values = prepared
        if any(axis.parameter not in flat for axis in plan.axes):
            return None

        coordinates = [axis.coordinate for axis in plan.axes]
        extra = sorted(
            plan.kernel.free_symbols - set(coordinates), key=lambda symbol: symbol.name
        )
        scalars = []
        for symbol in extra:
            if symbol not in flat:
                return None
            if torch.unique(flat[symbol].detach()).numel() != 1:
                return None
            scalars.append(flat[symbol][0].reshape(()))

        func = self._lambdify(
            tuple(coordinates + extra), plan.kernel, self._default_modules(), cacheable=True
        )
        panel_setup = self._build_shift_invariant_panels_torch(
            plan,
            flat,
            n_values,
            func,
            coordinates,
            extra,
            scalars,
            device=device,
            compute_dtype=compute_dtype,
        )
        if panel_setup is None:
            return None
        boundaries, indices, n_panels, max_cycles, max_sub_splits = panel_setup
        n_gauss, max_gauss, needed_gk_nodes, nyquist_exceeded = (
            self._select_shift_invariant_start_gauss(max_cycles, max_sub_splits)
        )

        eps_m = float(torch.finfo(_real_dtype(compute_dtype) or torch.float64).eps)
        abs_noise_floor = 64.0 * eps_m
        tol = _noise_limited_tol(self.shift_invariant_tol, compute_dtype)
        budget_elems = elements_budget(device, compute_dtype)

        previous: Optional[torch.Tensor] = None
        previous_rel: Optional[float] = None
        stalled = 0
        conv_status = "converged"
        conv_ok = False
        last_abs_err = float("inf")
        last_rel_err = float("inf")
        total_evals = 0
        err_tensor_flat: Optional[torch.Tensor] = None

        while True:
            n_gk = 2 * n_gauss + 1
            value, gk_err, pass_evals = self._shift_invariant_pass(
                func,
                boundaries,
                indices,
                scalars,
                n_gauss=n_gauss,
                device=device,
                dtype=compute_dtype,
                max_values=max_values,
                budget_elems=budget_elems,
            )
            total_evals += pass_evals
            disc_err = (
                torch.maximum(gk_err, torch.abs(value.detach() - previous.detach()).to(compute_dtype))
                if previous is not None
                else gk_err
            )
            err_tensor_flat = disc_err
            cur_peak = float(torch.max(torch.abs(value.detach())).item()) if value.numel() else 0.0
            scale_f = max(cur_peak, abs_noise_floor / max(tol, 1e-30))
            last_abs_err = float(torch.max(disc_err).item()) if disc_err.numel() else 0.0
            last_rel_err = last_abs_err / max(scale_f, 1e-300)
            thresh_f = max(tol * scale_f, abs_noise_floor)

            confirmed = (
                previous is not None
                or (self.nyquist_guard and max_cycles > 0.0 and last_abs_err <= 0.5 * thresh_f)
                or (last_abs_err <= 0.05 * thresh_f)
            )
            if not nyquist_exceeded and confirmed and (last_abs_err <= thresh_f):
                conv_ok, conv_status = True, "converged"
                break

            if _is_precision_stalled(last_rel_err, previous_rel, eps_m):
                stalled += 1
                if stalled >= 2:
                    _handle_nonconvergence(
                        policy,
                        f"shift-invariant quadrature reached floating-point precision floor at "
                        f"{n_gk} Kronrod nodes/panel (relative error {last_rel_err:.2e}, "
                        f"tolerance {tol:.2e}); use dtype=torch.float64 or higher node ceiling",
                    )
                    conv_ok, conv_status = False, "stalled"
                    break
            else:
                stalled = 0
            previous_rel = last_rel_err

            if n_gauss >= max_gauss:
                reason = (
                    f"estimated Nyquist requirement ({needed_gk_nodes} nodes per panel) exceeds "
                    f"shift_invariant_max_nodes ({self.shift_invariant_max_nodes})"
                    if nyquist_exceeded
                    else f"still changing at {n_gk} Kronrod nodes per panel (shift_invariant_max_nodes)"
                )
                _handle_nonconvergence(
                    policy,
                    f"shift-invariant quadrature {reason}; the result may be under-resolved",
                )
                conv_ok, conv_status = False, "max_nodes"
                break

            previous = value
            # gentle 1.5x growth avoids 4x 2D overshooting
            n_gauss = min(max_gauss, max(n_gauss + 4, int(math.ceil(n_gauss * 1.5))))

        return self._record_shift_invariant_report(
            value,
            err_tensor_flat,
            batch_shape=batch_shape,
            compute_dtype=compute_dtype,
            conv_ok=conv_ok,
            conv_status=conv_status,
            last_abs_err=last_abs_err,
            last_rel_err=last_rel_err,
            n_gauss=n_gauss,
            max_sub_splits=max_sub_splits,
            total_evals=total_evals,
        )

    # ------------------------------------------------------------------
    # Fast Path 3: Oscillatory infinite-domain half-period GK + CVZ
    # ------------------------------------------------------------------
    @staticmethod
    def _evaluate_cvz_prefix(
        self,
        env_func: Callable,
        lower_val: float,
        x_tail: torch.Tensor,
        omega_vec: torch.Tensor,
        phase0_vec: torch.Tensor,
        param_cols: Sequence[torch.Tensor],
        trig_kind: str,
        nodes_t: torch.Tensor,
        wk_t: torch.Tensor,
        wg_t: torch.Tensor,
        *,
        device: torch.device,
        dtype: torch.dtype,
        budget_elems: Optional[int] = None,
    ) -> Tuple[torch.Tensor, torch.Tensor, int, int]:
        """Integrate 16-panel zero-snapped near-origin prefix [lower_val, x_tail] with G15-K31."""
        n_batch = int(omega_vec.numel())
        n_gk = int(nodes_t.numel())
        n_prefix_panels = 16
        p_frac = torch.linspace(0.0, 1.0, n_prefix_panels + 1, device=device, dtype=dtype)
        span_pref = (x_tail - lower_val).unsqueeze(1)
        b_low = lower_val + span_pref * p_frac[:-1].unsqueeze(0)
        b_high = lower_val + span_pref * p_frac[1:].unsqueeze(0)
        p_mid = 0.5 * (b_low + b_high)
        p_half = 0.5 * (b_high - b_low)
        x_pref = p_mid.unsqueeze(-1) + p_half.unsqueeze(-1) * nodes_t.view(1, 1, n_gk)
        flat_x_pref = x_pref.reshape(n_batch, n_prefix_panels * n_gk)

        elem_cap = elements_budget(device, dtype) if budget_elems is None else int(budget_elems)
        chunk_b_pref = max(1, min(n_batch, max(1, elem_cap // (n_prefix_panels * n_gk))))
        pref_chunks: List[torch.Tensor] = []
        pref_err_chunks: List[torch.Tensor] = []
        for sb in range(0, n_batch, chunk_b_pref):
            eb = min(n_batch, sb + chunk_b_pref)
            nb = eb - sb
            p_bcast = [col[sb:eb].unsqueeze(1) for col in param_cols]
            fx = flat_x_pref[sb:eb]
            env_pref = _broadcast_values(
                env_func(fx, *p_bcast), fx.shape, device=device, dtype=dtype
            ).to(dtype)
            arg_pref = omega_vec[sb:eb].unsqueeze(1) * fx + phase0_vec[sb:eb].unsqueeze(1)
            trig_pref = torch.sin(arg_pref) if trig_kind == "sin" else torch.cos(arg_pref)
            f_pref = (env_pref * trig_pref).reshape(nb, n_prefix_panels, n_gk)
            pk_sub = (p_half[sb:eb] * torch.einsum("k,bpk->bp", wk_t, f_pref)).sum(dim=1)
            with torch.no_grad():
                pg_sub = (p_half[sb:eb].detach() * torch.einsum("k,bpk->bp", wg_t, f_pref.detach())).sum(dim=1)
                pref_err_chunks.append(torch.abs(pk_sub.detach() - pg_sub).to(dtype))
            pref_chunks.append(pk_sub)
        return (
            torch.cat(pref_chunks, dim=0),
            torch.cat(pref_err_chunks, dim=0),
            n_prefix_panels,
            int(n_batch * n_prefix_panels * n_gk),
        )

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
        """Evaluate Int_{lower_val}^{inf} env(x) * trig(omega*x + phase0) dx via CVZ."""
        if trig_kind == "exp_i":
            re_v, re_e, c1, s1, nn1, ev1 = self._evaluate_semi_infinite_cvz_ray(
                env_func, lower_val, omega_vec, phase0_vec, param_cols, "cos",
                device=device, dtype=dtype, tol=tol, policy=policy,
            )
            im_v, im_e, c2, s2, nn2, ev2 = self._evaluate_semi_infinite_cvz_ray(
                env_func, lower_val, omega_vec, phase0_vec, param_cols, "sin",
                device=device, dtype=dtype, tol=tol, policy=policy,
            )
            return (
                re_v + 1j * im_v,
                torch.hypot(re_e, im_e),
                c1 and c2,
                s1 if not c1 else s2,
                max(nn1, nn2),
                ev1 + ev2,
            )

        n_batch = int(omega_vec.numel())
        n_gauss = OSCILLATORY_INF_GK_GAUSS
        n_gk = 2 * n_gauss + 1
        nodes_t, wk_t, wg_t = _cached_gk_ref(n_gauss, device, dtype)
        budget_elems = elements_budget(device, dtype)

        abs_omega = torch.abs(omega_vec)
        sign_omega = torch.where(
            omega_vec.detach() >= 0,
            torch.ones(n_batch, device=device, dtype=dtype),
            -torch.ones(n_batch, device=device, dtype=dtype),
        )
        eff_phase = sign_omega * phase0_vec
        zero_shift = 0.0 if trig_kind == "sin" else 0.5 * math.pi
        h_step = math.pi / abs_omega

        # snap tail start to exact trig zero beyond 4 half-periods without breaking autograd
        min_tail_det = lower_val + 4.0 * h_step.detach()
        m_idx = torch.ceil(
            (abs_omega.detach() * min_tail_det + eff_phase.detach() - zero_shift) / math.pi
        )
        x_tail = (m_idx * math.pi + zero_shift - eff_phase) / abs_omega

        pref_k, pref_err, n_prefix_panels, total_evals = self._evaluate_cvz_prefix(
            env_func, lower_val, x_tail, omega_vec, phase0_vec, param_cols, trig_kind,
            nodes_t, wk_t, wg_t, device=device, dtype=dtype, budget_elems=budget_elems,
        )

        max_p = max(12, int(self.oscillatory_max_panels))
        m_panels = min(max_p, max(12, OSCILLATORY_INF_START_PANELS))
        converged = True
        status = "converged"
        atol_floor = max(1e-13, 64.0 * float(torch.finfo(dtype).eps))

        while True:
            j_idx = torch.arange(m_panels, device=device, dtype=dtype).unsqueeze(0)
            h_col = h_step.unsqueeze(1)
            lows = x_tail.unsqueeze(1) + j_idx * h_col
            mids = lows + 0.5 * h_col
            half_h = 0.5 * h_col
            x_pts = mids.unsqueeze(-1) + half_h.unsqueeze(-1) * nodes_t.view(1, 1, n_gk)
            flat_x = x_pts.reshape(n_batch, m_panels * n_gk)

            w_full = _cached_cvz_tensor(m_panels, device, dtype)
            w_prev = _cached_cvz_tensor(m_panels - 4, device, dtype)

            chunk_b = max(1, min(n_batch, max(1, budget_elems // (m_panels * n_gk))))
            tail_chunks: List[torch.Tensor] = []
            tail_err_chunks: List[torch.Tensor] = []
            gk_err_chunks: List[torch.Tensor] = []
            nondec_chunks: List[torch.Tensor] = []

            for sb in range(0, n_batch, chunk_b):
                eb = min(n_batch, sb + chunk_b)
                nb = eb - sb
                p_bcast = [col[sb:eb].unsqueeze(1) for col in param_cols]
                fx = flat_x[sb:eb]
                env_vals = _broadcast_values(
                    env_func(fx, *p_bcast), fx.shape, device=device, dtype=dtype
                ).to(dtype)
                arg_vals = omega_vec[sb:eb].unsqueeze(1) * fx + phase0_vec[sb:eb].unsqueeze(1)
                trig_vals = torch.sin(arg_vals) if trig_kind == "sin" else torch.cos(arg_vals)
                f_vals = (env_vals * trig_vals).reshape(nb, m_panels, n_gk)

                u_k = half_h[sb:eb] * torch.einsum("k,bmk->bm", wk_t, f_vals)
                t_full = (u_k * w_full.unsqueeze(0)).sum(dim=1)
                tail_chunks.append(t_full)
                with torch.no_grad():
                    u_k_det = u_k.detach()
                    u_g = half_h[sb:eb].detach() * torch.einsum("k,bmk->bm", wg_t, f_vals.detach())
                    gk_err_chunks.append(torch.abs(u_k_det - u_g).sum(dim=1).to(dtype))
                    t_prev = (u_k_det[:, :-4] * w_prev.unsqueeze(0)).sum(dim=1)
                    tail_err_chunks.append(torch.abs(t_full.detach() - t_prev).to(dtype))
                    nondec_chunks.append(torch.abs(u_k_det[:, -1]) > 2.0 * torch.abs(u_k_det[:, 0]) + atol_floor)

            total_evals += int(n_batch * m_panels * n_gk)
            tail_full = torch.cat(tail_chunks, dim=0)
            cvz_err = torch.cat(tail_err_chunks, dim=0)
            panel_gk_err = torch.cat(gk_err_chunks, dim=0)
            non_decreasing = bool(torch.any(torch.cat(nondec_chunks, dim=0)))

            est_val = pref_k + tail_full
            est_err = pref_err + panel_gk_err + cvz_err
            target_bound = atol_floor + tol * torch.abs(est_val).to(dtype)
            if not non_decreasing and bool(torch.all(est_err <= target_bound)):
                converged, status = True, "converged"
                break

            if m_panels >= max_p:
                converged, status = False, "max_nodes_reached"
                max_ratio = float(torch.max(est_err / target_bound).item())
                _handle_nonconvergence(
                    policy,
                    f"oscillatory infinite-tail CVZ quadrature reached "
                    f"oscillatory_max_panels={m_panels} with error/tolerance "
                    f"ratio {max_ratio:.2e} (tol={tol:.2e})",
                )
                break

            m_panels = min(max_p, m_panels + 16)

        return est_val, est_err, converged, status, int((n_prefix_panels + m_panels) * n_gk), total_evals

    def _evaluate_oscillatory_tail_integral(
        self,
        integral: Integral,
        free_symbols: Sequence[Symbol],
        params_list: Sequence[Any],
        *,
        dtype=None,
        device=None,
        strict: bool = False,
        on_nonconvergence: Optional[str] = None,
        **unused_solver_kwargs,
    ):
        """Evaluate 1D infinite oscillatory integrals via half-period GK + CVZ."""
        if not getattr(self, "oscillatory_tail_integration", True):
            return None
        plan = _oscillatory_infinite_plan(integral)
        if plan is None:
            return None

        policy = _normalize_policy(
            on_nonconvergence if on_nonconvergence is not None else self.on_nonconvergence,
            strict=strict,
            warn=self.warn_on_nonconvergence,
        )
        device, compute_dtype, _ = _resolve_refined_device_dtype(device, dtype)
        tol = _noise_limited_tol(self.oscillatory_tol, compute_dtype)

        prepared = _prepare_real_param_batch(
            free_symbols, params_list, device=device, dtype=compute_dtype
        )
        if prepared is None:
            return None
        flat, batch_shape, n_values = prepared

        needed = (
            plan.envelope.free_symbols | plan.omega.free_symbols | plan.phase0.free_symbols
        ) - {plan.variable}
        if any(sym not in flat for sym in needed):
            return None

        def lambdified(expression, arguments):
            return self._lambdify(
                tuple(arguments), expression, self._default_modules(), cacheable=True
            )

        omega_syms = sorted(plan.omega.free_symbols, key=lambda s: s.name)
        omega_raw = (
            lambdified(plan.omega, omega_syms)(*[flat[s] for s in omega_syms])
            if omega_syms
            else float(plan.omega)
        )
        omega_vec = torch.broadcast_to(
            _as_float_tensor(omega_raw).to(device=device, dtype=compute_dtype), (n_values,)
        )

        # require |omega| >= 0.25 for CVZ; route low-frequency entries to tanh-sinh adaptive GK
        osc_mask = torch.abs(omega_vec.detach()) >= 0.25
        if not bool(torch.any(osc_mask)):
            return None

        phase_syms = sorted(plan.phase0.free_symbols, key=lambda s: s.name)
        phase_raw = (
            lambdified(plan.phase0, phase_syms)(*[flat[s] for s in phase_syms])
            if phase_syms
            else float(plan.phase0)
        )
        phase_vec = torch.broadcast_to(
            _as_float_tensor(phase_raw).to(device=device, dtype=compute_dtype), (n_values,)
        )

        env_syms = sorted(plan.envelope.free_symbols - {plan.variable}, key=lambda s: s.name)

        def eval_ray(lower_bound: float, sign_x: float, mask: torch.Tensor):
            sub_omega = sign_x * omega_vec[mask]
            sub_phase = phase_vec[mask]
            sub_cols = [flat[s][mask] for s in env_syms]
            sub_env_expr = (
                plan.envelope if sign_x > 0 else plan.envelope.subs(plan.variable, -plan.variable)
            )
            env_fn = lambdified(sub_env_expr, (plan.variable, *env_syms))
            return self._evaluate_semi_infinite_cvz_ray(
                env_fn, lower_bound, sub_omega, sub_phase, sub_cols, plan.kind,
                device=device, dtype=compute_dtype, tol=tol, policy=policy,
            )

        out_dtype = _complex_dtype(compute_dtype) if plan.kind == "exp_i" else compute_dtype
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

        if bool(torch.all(osc_mask)):
            full_val = osc_val.to(out_dtype)
            full_err = osc_err
        else:
            low_mask = ~osc_mask
            full_val = torch.zeros(n_values, device=device, dtype=out_dtype)
            full_err = torch.zeros(n_values, device=device, dtype=compute_dtype)
            full_val = full_val.index_put((osc_mask.nonzero(as_tuple=True)[0],), osc_val.to(out_dtype))
            full_err = full_err.index_put((osc_mask.nonzero(as_tuple=True)[0],), osc_err)

            texpr_low = self.torchify(
                integral,
                params=list(free_symbols),
                change_of_variables_method="tanh-sinh",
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
            low_v = low_res.value.reshape(-1)
            full_val = full_val.index_put((low_mask.nonzero(as_tuple=True)[0],), low_v.to(out_dtype))
            full_err = full_err.index_put(
                (low_mask.nonzero(as_tuple=True)[0],), low_res.error_estimate.reshape(-1)
            )
            total_evals += low_res.n_evaluations
            max_nodes = max(max_nodes, low_res.n_nodes)
            if not low_res.converged:
                all_conv = False
                worst_status = low_res.status

        if plan.outer == "re":
            full_val = full_val.real if torch.is_complex(full_val) else full_val
        elif plan.outer == "im":
            full_val = full_val.imag if torch.is_complex(full_val) else torch.zeros_like(full_val)

        shaped_val = full_val.reshape(batch_shape) if batch_shape else full_val.reshape(())
        shaped_err = full_err.reshape(batch_shape) if batch_shape else full_err.reshape(())
        max_abs_err = float(torch.max(shaped_err).item()) if shaped_err.numel() else 0.0
        scale = max(
            float(torch.max(torch.abs(shaped_val)).item()) if shaped_val.numel() else 0.0, 1e-300
        )

        self.last_diagnostics.append(
            ConvergenceReport(
                converged=all_conv,
                status=worst_status,
                error_estimate=max_abs_err,
                rel_error_estimate=max_abs_err / scale,
                n_nodes=int(max_nodes),
                method="oscillatory_cvz",
                truncation_estimate=0.0,
                error_tensor=shaped_err,
                n_evaluations=int(total_evals),
                strategy="oscillatory-cvz",
            )
        )
        return shaped_val

    @staticmethod
    def _report_to_info(rep: ConvergenceReport, val_t: Any) -> IntegrationResult:
        """Convert a ConvergenceReport and evaluated tensor into an IntegrationResult."""
        vt = val_t if torch.is_tensor(val_t) else _as_float_tensor(val_t)
        re_t = vt.real if torch.is_complex(vt) else vt
        im_t = vt.imag if torch.is_complex(vt) else torch.zeros_like(re_t)
        q_err = (
            rep.error_tensor.to(dtype=re_t.dtype, device=re_t.device)
            if rep.error_tensor is not None
            else torch.full_like(
                re_t, float(rep.error_estimate if math.isfinite(rep.error_estimate) else 0.0)
            )
        )
        trunc_t = (
            torch.full_like(re_t, float(rep.truncation_estimate))
            if rep.truncation_estimate is not None
            else None
        )
        strat = rep.strategy or rep.method.replace("_", "-")
        return IntegrationResult(
            real=re_t,
            imag=im_t,
            error_estimate=q_err if trunc_t is None else (q_err + trunc_t),
            quadrature_error=q_err,
            truncation_error=trunc_t,
            converged=rep.converged,
            status=rep.status,
            n_nodes=rep.n_nodes,
            n_evaluations=rep.n_evaluations,
            strategy=strat,
        )

    @staticmethod
    def _reraise_if_out_of_memory(
        exc: BaseException,
        integral_node: Integral,
        params_list: Sequence[Any],
        solver: str,
        solver_kwargs: Dict[str, Any],
    ) -> None:
        """Wrap device out-of-memory failures in an informative MemoryError."""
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
            f"~{n_values} parameter values with solver='{solver}' ({solver_kwargs})."
        ) from exc

    def _solve_single_integral(
        self,
        integral_node: Integral,
        free_symbols: List[Symbol],
        params_list: List[Any],
        params_values: Any,
        *,
        solver: str,
        change_of_variables_method: str,
        cov_eps: Optional[float],
        smart: bool,
        use_strict: bool,
        policy: str,
        need_diag: bool,
        return_info: bool,
        child_infos: List[IntegrationResult],
        solver_kwargs: Dict[str, Any],
    ) -> torch.Tensor:
        """Dispatch a single Integral node across fast paths and fallback solvers."""
        if smart:
            for evaluator in (
                lambda: self._evaluate_separable_integral(
                    integral_node, free_symbols, params_list, strict=use_strict, **solver_kwargs
                ),
                lambda: self._evaluate_shift_invariant_integral(
                    integral_node, free_symbols, params_list, strict=use_strict,
                    on_nonconvergence=policy, **solver_kwargs,
                ),
                lambda: self._evaluate_oscillatory_tail_integral(
                    integral_node, free_symbols, params_list, strict=use_strict,
                    on_nonconvergence=policy, **solver_kwargs,
                ),
            ):
                fast_val = evaluator()
                if fast_val is not None:
                    if return_info and self.last_diagnostics:
                        child_infos.append(self._report_to_info(self.last_diagnostics[-1], fast_val))
                    return fast_val

        texpr = self.torchify(
            integral_node,
            params=free_symbols,
            change_of_variables_method=change_of_variables_method,
            cov_eps=cov_eps,
        )
        adaptive_keys = (
            "rtol", "atol", "n_gauss", "start_panels",
            "max_panels", "chunk_size_params", "device", "dtype",
        )
        if solver == "adaptive":
            ad_kwargs = {k: solver_kwargs[k] for k in adaptive_keys if k in solver_kwargs}
            info = texpr.integrate_adaptive(
                params_values=params_values, on_nonconvergence=policy, **ad_kwargs
            )
            re_part, im_part = info.real, info.imag
            val_norm = torch.hypot(re_part, im_part)
            scale = max(float(torch.max(val_norm).item()) if val_norm.numel() else 0.0, 1e-300)
            q_max = float(torch.max(info.quadrature_error).item()) if info.quadrature_error.numel() else 0.0
            t_max = (
                float(torch.max(info.truncation_error).item())
                if info.truncation_error is not None and info.truncation_error.numel()
                else None
            )
            self.last_diagnostics.append(
                ConvergenceReport(
                    converged=info.converged,
                    status=info.status,
                    error_estimate=q_max,
                    rel_error_estimate=q_max / scale,
                    n_nodes=info.n_nodes,
                    method="adaptive_gk",
                    truncation_estimate=t_max,
                    error_tensor=info.quadrature_error,
                    n_evaluations=info.n_evaluations,
                    strategy="adaptive-gk",
                )
            )
            if return_info:
                child_infos.append(info)
        elif solver == "batched":
            if need_diag:
                re_part, im_part, err_t, rep = texpr.torch_integrate_batched(
                    params_values=params_values,
                    return_error=True,
                    return_diagnostics=True,
                    strict=use_strict,
                    on_nonconvergence=policy,
                    **solver_kwargs,
                )
                self.last_diagnostics.append(rep)
                if return_info:
                    trunc_t, _ = texpr.estimate_truncation_error(
                        params_values=params_values,
                        device=re_part.device,
                        dtype=re_part.dtype,
                        is_open_rule=True,
                    )
                    child_infos.append(
                        IntegrationResult(
                            real=re_part,
                            imag=im_part,
                            error_estimate=err_t if trunc_t is None else (err_t + trunc_t),
                            quadrature_error=err_t,
                            truncation_error=trunc_t,
                            converged=rep.converged,
                            status=rep.status,
                            n_nodes=rep.n_nodes,
                            n_evaluations=rep.n_evaluations,
                            strategy="batched",
                        )
                    )
            else:
                re_part, im_part = texpr.torch_integrate_batched(
                    params_values=params_values, **solver_kwargs
                )
                self.last_diagnostics.append(
                    ConvergenceReport(
                        converged=True,
                        status="fixed_grid",
                        error_estimate=float("nan"),
                        rel_error_estimate=float("nan"),
                        n_nodes=int(solver_kwargs.get("N", 121)),
                        method="batched",
                        strategy="batched",
                    )
                )
        else:
            re_part, im_part = texpr.torchquad_integrate_vectorized(
                params_values=params_values, **solver_kwargs
            )
            if need_diag:
                n_curr = int(solver_kwargs.get("N", 101))
                n_coarse = max(3, (n_curr // 2) | 1)
                kw_coarse = dict(solver_kwargs)
                kw_coarse["N"] = n_coarse
                re_c, im_c = texpr.torchquad_integrate_vectorized(
                    params_values=params_values, **kw_coarse
                )
                diff_mag = torch.hypot(re_part - re_c, im_part - im_c)
                disc_err = float(torch.max(diff_mag).item())
                scale = max(float(torch.max(torch.hypot(re_part, im_part)).item()), 1e-300)
                rel_err = disc_err / scale
                eff_tol = _noise_limited_tol(1e-8, re_part.dtype)
                conv = rel_err <= eff_tol
                if not conv:
                    _emit_convergence_warning(
                        f"vectorized quadrature with N={n_curr} did not meet tolerance "
                        f"{eff_tol:.2e} (estimated relative error {rel_err:.2e})",
                        strict=use_strict,
                        on_nonconvergence=policy,
                    )
                rep = ConvergenceReport(
                    converged=conv,
                    status="converged" if conv else "underresolved",
                    error_estimate=disc_err,
                    rel_error_estimate=rel_err,
                    n_nodes=n_curr,
                    method="vectorized",
                    error_tensor=diff_mag,
                    strategy="vectorized",
                )
                self.last_diagnostics.append(rep)
                if return_info:
                    child_infos.append(self._report_to_info(rep, re_part + 1j * im_part))
            else:
                self.last_diagnostics.append(
                    ConvergenceReport(
                        converged=True,
                        status="fixed_grid",
                        error_estimate=float("nan"),
                        rel_error_estimate=float("nan"),
                        n_nodes=int(solver_kwargs.get("N", 101)),
                        method="vectorized",
                        strategy="vectorized",
                    )
                )

        return re_part + 1j * im_part if torch.any(im_part != 0) else re_part

    def _aggregate_child_results(
        self,
        expr: Any,
        re_val: Any,
        im_val: Any,
        child_infos: List[IntegrationResult],
        n_free_symbols: int,
        solver_kwargs: Dict[str, Any],
        *,
        dummy_fn: Optional[Callable] = None,
        base_args: Optional[Sequence[Any]] = None,
        n_children: int = 0,
    ) -> IntegrationResult:
        """Aggregate child IntegrationResult diagnostics across an outer expression."""
        dev_i = (
            re_val.device
            if torch.is_tensor(re_val)
            else torch.device(solver_kwargs.get("device") or "cpu")
        )
        dt_i = (
            re_val.dtype
            if torch.is_tensor(re_val)
            else torch.dtype(solver_kwargs.get("dtype") or torch.float64)
        )
        re_t = re_val if torch.is_tensor(re_val) else torch.tensor(float(re_val), device=dev_i, dtype=dt_i)
        im_t = im_val if torch.is_tensor(im_val) else torch.tensor(float(im_val), device=dev_i, dtype=dt_i)

        if not child_infos:
            info = IntegrationResult(
                real=re_t,
                imag=im_t,
                error_estimate=torch.zeros_like(re_t),
                quadrature_error=torch.zeros_like(re_t),
                truncation_error=None,
                converged=True,
                status="converged",
                n_nodes=0,
                n_evaluations=0,
                strategy="constant",
            )
            self.last_result = info
            return info

        strategies = {ci.strategy for ci in child_infos}
        comb_strategy = next(iter(strategies)) if len(strategies) == 1 else "composite"
        comb_conv = all(ci.converged for ci in child_infos)
        comb_status = next((ci.status for ci in child_infos if not ci.converged), "converged")

        if len(child_infos) == 1 and isinstance(expr, Integral):
            q_comb = child_infos[0].quadrature_error
            t_comb = child_infos[0].truncation_error
            tot_comb = child_infos[0].error_estimate
        else:
            q_comb = torch.zeros_like(re_t)
            t_parts: List[torch.Tensor] = []
            for idx_c, ci in enumerate(child_infos):
                if dummy_fn is not None and base_args is not None and n_children > 0:
                    pos = n_free_symbols + idx_c
                    h_fd = torch.maximum(
                        ci.error_estimate.to(dtype=re_t.dtype), torch.full_like(re_t, 1e-11)
                    )
                    args_plus = list(base_args)
                    args_plus[pos] = args_plus[pos] + h_fd
                    with torch.no_grad():
                        p_val = dummy_fn(*args_plus)
                        if not torch.is_tensor(p_val):
                            p_val = torch.as_tensor(p_val, device=dev_i, dtype=re_t.dtype)
                        base_val = re_t + 1j * im_t if torch.is_complex(p_val) else re_t
                        sens = torch.abs(p_val - base_val) / h_fd
                    q_comb = q_comb + sens.to(re_t.dtype) * ci.quadrature_error.to(re_t.dtype)
                    if ci.truncation_error is not None:
                        t_parts.append(sens.to(re_t.dtype) * ci.truncation_error.to(re_t.dtype))
                else:
                    q_comb = q_comb + ci.quadrature_error.to(device=dev_i, dtype=re_t.dtype)
                    if ci.truncation_error is not None:
                        t_parts.append(ci.truncation_error.to(device=dev_i, dtype=re_t.dtype))
            t_comb = sum(t_parts) if t_parts else None
            tot_comb = q_comb if t_comb is None else (q_comb + t_comb)

        info = IntegrationResult(
            real=re_t,
            imag=im_t,
            error_estimate=tot_comb,
            quadrature_error=q_comb,
            truncation_error=t_comb,
            converged=comb_conv,
            status=comb_status,
            n_nodes=max(ci.n_nodes for ci in child_infos),
            n_evaluations=sum(ci.n_evaluations for ci in child_infos),
            strategy=comb_strategy,
            details={"children": len(child_infos)},
        )
        self.last_result = info
        return info

    def eval_numeric(
        self,
        expr,
        params_values=None,
        solver: str = "batched",
        change_of_variables_method: str = "tangent",
        cov_eps: Optional[float] = None,
        smart: bool = True,
        return_diagnostics: bool = False,
        return_info: bool = False,
        strict: Optional[bool] = None,
        check_convergence: bool = False,
        on_nonconvergence: Optional[str] = None,
        **solver_kwargs,
    ):
        """Evaluate a SymPy expression containing Integral nodes numerically.

        Examples
        --------
        1. Scalar oscillatory infinite integral (modified Bessel ``K_0(1)`` via CVZ):
            
        >>> import sympy as sp
        >>> from torchsympy import TorchSymPy
        >>> x = sp.Symbol("x", real=True)
        >>> val = TorchSymPy().eval_numeric(sp.Integral(sp.cos(x) / sp.sqrt(x**2 + 1), (x, 0, sp.oo)))
        >>> round(float(val), 7)
        0.4210244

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
        
        use_strict = self.strict if strict is None else bool(strict)
        policy = _normalize_policy(
            on_nonconvergence if on_nonconvergence is not None else self.on_nonconvergence,
            strict=use_strict,
            warn=self.warn_on_nonconvergence,
        )
        self.last_diagnostics = []

        if solver not in ("batched", "vectorized", "adaptive"):
            raise ValueError(
                f"Unknown solver '{solver}'. Expected 'batched', 'vectorized', or 'adaptive'."
            )
        if isinstance(expr, Eq):
            expr = expr.rhs

        free_symbols = sorted(expr.free_symbols, key=lambda symbol: symbol.name)
        params_list = self._split_params_for_lambdify(params_values, len(free_symbols))
        has_grad_input = any(torch.is_tensor(p) and p.requires_grad for p in params_list)
        is_batched = has_grad_input or any(
            (torch.is_tensor(p) and p.ndim > 0) or (isinstance(p, np.ndarray) and p.ndim > 0)
            for p in params_list
        )
        need_diag = bool(return_diagnostics or return_info or check_convergence or use_strict)
        child_infos: List[IntegrationResult] = []

        def run_node(node: Integral):
            if node.function.is_zero is True or node.function == 0:
                return None
            try:
                return self._solve_single_integral(
                    node,
                    free_symbols,
                    params_list,
                    params_values,
                    solver=solver,
                    change_of_variables_method=change_of_variables_method,
                    cov_eps=cov_eps,
                    smart=smart,
                    use_strict=use_strict,
                    policy=policy,
                    need_diag=need_diag,
                    return_info=return_info,
                    child_infos=child_infos,
                    solver_kwargs=solver_kwargs,
                )
            except (IndexError, RuntimeError, MemoryError) as exc:
                self._reraise_if_out_of_memory(exc, node, params_list, solver, solver_kwargs)
                raise

        if not is_batched:
            def walk_scalar(node):
                if isinstance(node, Integral):
                    value = run_node(node)
                    if value is None:
                        return SympyFloat(0.0)
                    if torch.is_tensor(value):
                        if value.numel() != 1:
                            raise RuntimeError(
                                f"Expected a scalar result for {node}; got shape {tuple(value.shape)}"
                            )
                        value = value.item()
                    if isinstance(value, complex):
                        if abs(value.imag) < 1e-12:
                            return SympyFloat(value.real)
                        return SympyFloat(value.real) + sympy_I * SympyFloat(value.imag)
                    return SympyFloat(value)
                if not node.args:
                    return node
                return node.func(*[walk_scalar(arg) for arg in node.args])

            out_scalar = walk_scalar(expr)
            if return_info:
                c_val = complex(out_scalar)
                return self._aggregate_child_results(
                    expr,
                    torch.tensor(c_val.real, dtype=torch.float64),
                    torch.tensor(c_val.imag, dtype=torch.float64),
                    child_infos,
                    len(free_symbols),
                    solver_kwargs,
                )
            if return_diagnostics:
                return out_scalar, list(self.last_diagnostics)
            return out_scalar

        dummy_map: Dict[Symbol, Any] = {}

        def walk_batched(node):
            if isinstance(node, Integral):
                value = run_node(node)
                if value is None:
                    return SympyFloat(0.0)
                dummy = Symbol(f"_en_{len(dummy_map)}")
                dummy_map[dummy] = value
                return dummy
            if not node.args:
                return node
            return node.func(*[walk_batched(arg) for arg in node.args])

        expr_with_dummies = walk_batched(expr)
        args_symbols = free_symbols + list(dummy_map)
        args_values = [
            p if torch.is_tensor(p) else torch.as_tensor(p) for p in params_list
        ] + list(dummy_map.values())

        outer_func = self._lambdify(
            tuple(args_symbols), expr_with_dummies, self._default_modules(), cacheable=True
        )
        result = outer_func(*args_values)
        if torch.is_tensor(result):
            re_out, im_out = _split_real_imag(result)
        elif isinstance(result, complex):
            re_out, im_out = SympyFloat(result.real), SympyFloat(result.imag)
        else:
            re_out, im_out = SympyFloat(result), SympyFloat(0.0)

        if return_info:
            return self._aggregate_child_results(
                expr,
                re_out,
                im_out,
                child_infos,
                len(free_symbols),
                solver_kwargs,
                dummy_fn=outer_func,
                base_args=args_values,
                n_children=len(dummy_map),
            )
        if return_diagnostics:
            return re_out, im_out, list(self.last_diagnostics)
        return re_out, im_out
