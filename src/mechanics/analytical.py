# -*- coding: utf-8 -*-
"""
mechanics/analytical.py

Definition of the class `analytical`, moved out of mechanics.py.

This file is not a standalone module. It is executed by
    analytical = include_class("analytical.py", globals())
at the place where the class used to be defined, in the global namespace of
mechanics/mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""


class analytical(branch):
    """
    Sub Class for Analytical (Lagrangian and Hamiltonian) Mechanics.
    """

    def __init__(self):
        super().__init__()
        self.name = "analytical"

        self.x, self.y, self.z = [x, y, z]
        self.f, self.q, self.u, self.v = [f, q, u, v]
        self.T = self.kinetic_energy   = Eq(S('T'), T)
        self.V = self.potential_energy = Eq(S('V'), V)

####---->   Lagrangian Mechanics
        self.L = L
        self.Lag = self.Lagrangian = Eq(L, self.T.rhs - self.V.rhs)
        self.Eulers_equation = Eq(Sum((-1)**n*D(D(f, u), (t, n)), (n, 1, m)), 0)
        self.Lagrange_equations_I = Eq(D(D(L, q_idot), t) - D(L, q_i), 0)
        #self.Lagrange_equations_II with constraints todo

####---->   Hamiltonian Mechanics
        self.H = self.Hamiltonian = Eq(S('H'), Sum(p_i*q_idot, (i, 1, n)) - L)
        self.F_i = Eq(S('F_i'), D(L, q_i))
        self.q_i = q_i
        self.p_i = Eq(p_i, D(L, q_idot))
        self.q_idot = self.Hamiltons_equations_I  = Eq(q_idot,  D(H, p_i))
        self.p_idot = self.Hamiltons_equations_II = Eq(p_idot, -D(H, q_i))

#### Methods
####----> Eulers_equation_sympy
    @staticmethod
    def Eulers_equation_sympy(L, funcs=(), vars=()):
        r"""
        Modified verbose version of sympy.calculus.euler.euler_equations.

        Find the Euler-Lagrange equations [1] for a given Lagrangian.

               ∞
            _____
            ╲
             ╲            n + 1
     dF       ╲      n   d
    ───── =   ╱  (-1) ⋅─────────(f(u(x), x)) = 0
     du      ╱           n   (a)
            ╱          dx  du_(n)(x)
            ‾‾‾‾‾
            n = 0

        Parameters
        ==========

        L : Expr
            The Lagrangian that should be a function of the functions listed
            in the second argument and their derivatives.

            For example, in the case of two functions `f(x,y)`, `g(x,y)` and
            two independent variables `x`, `y` the Lagrangian would have the form:

                .. math:: L\left(f(x,y),g(x,y),\frac{\partial f(x,y)}{\partial x},
                          \frac{\partial f(x,y)}{\partial y},
                          \frac{\partial g(x,y)}{\partial x},
                          \frac{\partial g(x,y)}{\partial y},x,y\right)

            In many cases it is not necessary to provide anything, except the
            Lagrangian, it will be auto-detected (and an error raised if this
            couldn't be done).

        funcs : Function or an iterable of Functions
            The functions that the Lagrangian depends on. The Euler equations
            are differential equations for each of these functions.

        vars : Symbol or an iterable of Symbols
            The Symbols that are the independent variables of the functions.

        Returns
        =======

        eqns : list of Eq
            The list of differential equations, one for each function.

        Examples
        ========

        >>> from sympy import Symbol, Function
        >>> from sympy.calculus.euler import euler_equations
        >>> x = Function('x')
        >>> t = Symbol('t')
        >>> L = (x(t).diff(t))**2/2 - x(t)**2/2
        >>> euler_equations(L, x(t), t)
        [Eq(-x(t) - Derivative(x(t), (t, 2)), 0)]
        >>> u = Function('u')
        >>> x = Symbol('x')
        >>> L = (u(t, x).diff(t))**2/2 - (u(t, x).diff(x))**2/2
        >>> euler_equations(L, u(t, x), [t, x])
        [Eq(-Derivative(u(t, x), (t, 2)) + Derivative(u(t, x), (x, 2)), 0)]

        x = Symbol('x')
        u = Function('u')(x)
        f = Function('f')(u,x)
        omech.analytical.Eulers_equation_sympy(f,[u],x)

        References
        ==========

        [1] http://en.wikipedia.org/wiki/Euler%E2%80%93Lagrange_equation

        """
        funcs = tuple(funcs) if iterable(funcs) else (funcs,)

        if not funcs:
            funcs = tuple(L.atoms(Function))
        else:
            for f_item in funcs:
                if not isinstance(f_item, Function):
                    raise TypeError('Function expected, got: %s' % f_item)

        vars = tuple(vars) if iterable(vars) else (vars,)

        if not vars:
            vars = funcs[0].args
        else:
            vars = tuple(sympify(var) for var in vars)

        if not all(isinstance(v, Symbol) for v in vars):
            raise TypeError('Variables are not symbols, got %s' % vars)

        for f_item in funcs:
            if not vars == f_item.args:
                raise ValueError("Variables %s don't match args: %s" % (vars, f_item))

        order = max(len(d.variables) for d in L.atoms(Derivative)
                    if d.expr in funcs)

        eqns, steps = [], []
        for f_item in funcs:
            eq = diff(L, f_item)
            # Verbose calculation steps.
            sL = Function('L')(*funcs)
            steps.append(Eq(Derivative(sL, f_item), diff(L, f_item)))
            for i in range(1, order + 1):
                for p in combinations_with_replacement(vars, i):
                    eq = eq + S.NegativeOne**i*diff(L, diff(f_item, *p), *p)
            eqns.append(Eq(eq, 0))

        return (eqns, steps)

####----> Eulers_equation_1D
    @staticmethod
    def Eulers_equation_1D(f, uns, ivar):
        """
        Eulers_equation_1D(f, uns, ivar)
        f: f(x, u(x), u_x(x), ...) is known as the density of the functional F.
           u_x = du/dx
        uns: Dependent functions and their derivatives, [u(x), u_x(x)].
        ivar: Independent variable x or t.

        u = Function('u')(x)
        f = Function('f')(u, x)
        omech.analytical.Eulers_equation_1D(f, [u], x)
        omech.analytical.Eulers_equation_1D(f, [u, u.diff(x)], x)
        omech.analytical.Eulers_equation_1D(f, [u, u.diff(x, 2)], x)
        """
        _sum = 0
        steps = []
        for n_idx in range(0, len(uns)):
            df_du = diff(f, uns[n_idx])
            # Verbose calculation steps.
            sL = Function('L')(*uns)
            steps.append(Eq(D(sL, uns[n_idx]), df_du))
            _sum = _sum + S.NegativeOne**n_idx*diff(df_du, (ivar, n_idx), evaluate=False)

        eqn = Eq(_sum, 0)
        return (eqn, steps)

####----> Hamiltons_equations
    def Hamiltons_equations(self, pL, lst_qi, lst_qidot, lst_pi, lst_pidot):
        """
        Usage:
        ======
        lst_qi    = [x, y, z]
        lst_qidot = [xdot, ydot, zdot]
        lst_pi    = [px, py, pz]
        lst_pidot = [pxdot, pydot, pzdot]
        pL = omech.analytical.L

        [lst_qidot, lst_pidot] = omech.analytical.Hamiltons_equations(pL, lst_qi, lst_qidot, lst_pi, lst_pidot)
        display(lst_qidot, lst_pidot)

        1. Calculate generalized momenta by taking derivative of Lagrangian with respect to q_idot.
        2. Solve q_idots from generalized momenta equations.
        3. Replace q_idots in Lagrangian with corresponding generalized momenta.
        4. Replace pi*qidot in Hamiltonian with expressions written in terms of generalized momenta.
        5. Calculate qidot, p_idot by Hamilton's equations.
        """
        self.L = pL
        # 1. Calculate generalized momenta by taking derivative of Lagrangian with respect to q_idot.
        dim = len(lst_qidot)
        eq_pis, sol_qidots, res_qidots, res_pidots = [], [], [], []
        sub_qidots = dict()
        for i in range(dim):
            """
            eq_px = omech.analytical.p_i.xreplace({L: omech.analytical.L.rhs, q_idot: xdot, p_i: px}).doit() -> p_x = m*xdot
            eq_py = omech.analytical.p_i.xreplace({L: omech.analytical.L.rhs, q_idot: ydot, p_i: py}).doit()
            eq_pz = omech.analytical.p_i.xreplace({L: omech.analytical.L.rhs, q_idot: zdot, p_i: pz}).doit()
            """
            ieq_pi = self.p_i.xreplace({L: self.L.rhs, q_idot: lst_qidot[i], p_i: lst_pi[i]}).doit()
            eq_pis.append(ieq_pi)

        # 2. Solve q_idots from generalized momenta equations.
        for i in range(dim):
            """
            sol_x_dot = solve(eq_px, xdot)[0]
            sol_y_dot = solve(eq_py, ydot)[0]
            sol_z_dot = solve(eq_pz, zdot)[0]
            """
            isol = solve(eq_pis[i], lst_qidot[i])[0]
            sol_qidots.append(isol)

        # 3. Replace q_idots in Lagrangian with corresponding generalized momenta.
        for i in range(dim):
            # sub_qidots = {xdot: sol_x_dot, ydot: sol_y_dot, zdot: sol_z_dot}
            sub_qidots[lst_qidot[i]] = sol_qidots[i]
        self.L = self.L.subs(sub_qidots)

        # 4. Replace pi*qidot in Hamiltonian with expressions written in terms of generalized momenta.
        # piqidot = Matrix([[px, py, pz]]).dot(Matrix([[sol_x_dot, sol_y_dot, sol_z_dot]]))
        piqidot = Matrix([lst_pi]).dot(Matrix([sol_qidots]))
        sub_H = {n: 1, L: self.L.rhs, p_i*q_idot: piqidot}
        self.H = self.Hamiltonian = Eq(self.H.lhs, ratsimp(self.H.rhs.xreplace(sub_H).doit()))

        # 5. Calculate qidot, p_idot by Hamilton's equations.
        for i in range(dim):
            """
            xdot = omech.analytical.q_idot.xreplace({H: omech.analytical.H.rhs, p_i: px, q_idot: xdot})
            ydot = omech.analytical.q_idot.xreplace({H: omech.analytical.H.rhs, p_i: py, q_idot: ydot})
            zdot = omech.analytical.q_idot.xreplace({H: omech.analytical.H.rhs, p_i: pz, q_idot: zdot})
            pxdot = omech.analytical.p_idot.xreplace({H: omech.analytical.H.rhs, q_i: x, p_idot: pxdot})
            pydot = omech.analytical.p_idot.xreplace({H: omech.analytical.H.rhs, q_i: y, p_idot: pydot})
            pzdot = omech.analytical.p_idot.xreplace({H: omech.analytical.H.rhs, q_i: z, p_idot: pzdot})
            """
            iqidot = self.q_idot.xreplace({H: self.H.rhs, p_i: lst_pi[i], q_idot: lst_qidot[i]}).doit()
            ipidot = self.p_idot.xreplace({H: self.H.rhs, q_i: lst_qi[i], p_idot: lst_pidot[i]}).doit()
            res_qidots.append(iqidot)
            res_pidots.append(ipidot)

        if self.verbose:
            libsympy.pprints(
                pL, lst_qi, lst_qidot, lst_pi, lst_pidot, self.p_i,
                eq_pis, sub_qidots, self.L,
                sub_H, self.H,
                self.Hamiltons_equations_I,
                self.Hamiltons_equations_II,
                *res_qidots,
                *res_pidots,
                output_style=self.output_style)

        return (res_qidots, res_pidots)

    @staticmethod
    def __doc__():
        return "Sub Class for Analytical (Lagrangian and Hamiltonian) Mechanics."
