# -*- coding: utf-8 -*-
"""
quantum_mechanics/perturbation.py

This file is not a standalone module. It is executed by
    perturbation = include_class("perturbation.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class perturbation(branch):
    """
    Sub class for perturbation theory (nondegenerate).
    """
    
    def define_symbols(self):
        global Hp
        Hp = Operator('Hprime') # Perturbation onto Hamiltonian
    
    def __init__(self, parent):
        super().__init__()
        self.define_symbols()
        self.Hp = Hp
        self.parent = parent
        self.name = "Perturbation Theory"

        # 1st order nondegenerate perturbation for energy. E_n^1.
        self.En1_ND_PT   = Eq( var(r"E_n^1=\langle{\psi_n^0}|H^\prime|\psi_n^0\rangle"), Integral(conjugate(parent.Psi)*qapply(self.Hp*parent.Psi), (x,xmin,xmax)) ) # todo add summation 2nd order pert.
        self.En1_ND_PT_bk = Eq( var(r"E_n^1=\langle{n}|H^\prime|n\rangle"), qapply(nb*Hp*nk) ) # <n|H'|n>
        self.En_ND_PT1 = En0().rhs + self.En1_ND_PT.rhs
        self.nondegenerate_perturbation_theory_En_1ord = self.En1_ND_PT
        self.nondegenerate_perturbation_theory_En_1ord_bk = self.En1_ND_PT_bk
        self.psi1n = lambda imin=-2, imax=2, total=0: [total := total + qapply(psi0b(k)*Hp*psi0k(n)).subs({k:i})*psi0k(i)/(En0(n).rhs-En0(i).rhs) for i in list(Range(n+imin, n+imax+1)) if i != n][-1]

#### Nondegenerate Perturbation Theory
#### ----> n^th order nondegenerate perturbation for energy.
    def En_ND_PT(self, order, psi0c, psi0, Hp, En0, k2min=None, k2max=None):
        if k2min is None:
            k2min = k2
        if k2max is None:
            k2max = k2
        """
        psi0  = |n0>, Unperturbed states, wavefunction or eigenket.
        psi0c = <m0|, Unperturbed states, dual (complex conjugate) of the 
                      wavefunction or eigenbra.
        Hp = perturbation term added to the Hamiltonian.
             Hp is assumed as Hermitian. Dagger(V(i,j)) = V(j,i)
        En0 = Unperturbed eigen-energy value function.
        imin = 
        imax =
        
        total_even = 0
        nums = [1,2,3,4,5]
        s = [total_even := total_even+x for x in nums if x % 2 == 0] # > [2,6]
        
        f  = oqmec.qho.nb(n)*oqmec.qho.x2op.rhs*oqmec.qho.nk(k)
        s1 = Dagger(f)*f
        s2 = qapply(s1)
        s3 = Sum(s2.subs({k:i}), (i,n-2,n+2))
        
        total = 0
        indices = Range(n-2,n+3)
        s = [total := total+s2.subs({k:i}) for i in indices if i != n]
        s = [total := total+norm2_matrix_s2.subs({k:i}) for i in indices if i != n]
        
        
        for i in Range(imin, imax):
            if i != n:
                # if psi0 is not a wavefunction
                S = S + norm2_matrix_s2.subs({k:i}) / (En0(n).rhs-En0(i).rhs)
        
        OLD CODE
        ========
        def En_ND_PT(self, order, psi0c, psi0, Hp, En0, **kwargs):
            kstates = Range(kwargs["kmin"], kwargs["kmax"]+1)
        
            total = 0
            matrix = psi0c(n)*Hp*psi0(k)            # Braket case. <n|H'|m> 
            norm2_matrix_s1 = Dagger(matrix)*matrix # |<n|H'|m>|^2 = <m|H'|n><n|H'|m>
            norm2_matrix_s2 = simplify(qapply(norm2_matrix_s1))
            indices = Range(imin, imax+1)
            # sum(|<n|V|m>|^2 / (En0-Em0), m!=n)
            # Iterate over i; symbolicly i=k.
            sum_list = [total := total+norm2_matrix_s2.subs({k:i})/(En0(n).rhs-En0(i).rhs) for i in indices if i != n]
            res = Eq( var(r"E_n^2"), total )
        
        Usage
        =====
            res =  oqmec.En_ND_PT(2, psi0b, psi0k, Hp, En0, k2min=k, k2max=k)
            
            kmin,kmax = [n-4,n+4]
            lmin,lmax = [kmin,kmax]
            psi0c = oqmec.qho.nb
            psi0  = oqmec.qho.nk
            En0   = oqmec.qho.En
            Hp = S(1)/2*m_*alpha**2*oqmec.qho.x2op.rhs
            Hp = S(1)/4*hbar*w*(oqmec.qho.a + oqmec.qho.ad)**4
            res = oqmec.En_ND_PT(3, oqmec.qho.nb, oqmec.qho.nk, oqmec.Hp, oqmec.qho.En, k2min=n-2, k2max=n+2)
        """
        self.Hp = Hp
        V_ij  = lambda i=i,j=j: qapply(psi0c(i)*qapply(Hp*psi0(j))) # <i0|V|j0> Application of qapply step by step gives result faster than multiplication.
        dE_ni = lambda n=n,i=i: (En0(n).rhs-En0(i).rhs)  # E_n^(0)-E_i^(0)
        
        # 1st order perturbation to energy.
        if order == 1:
            if type(psi0(n)) in (Ket, SHOKet):
                total = V_ij(n,n)
                total_qa = qapply(total)
            else:
                integral = Integral(psi0c*qapply(Hp*psi0), (x,xmin,xmax))
                res = integral.doit()
        
        # 2nd order perturbation to energy.
        if order == 2:
            sum_Vkn = 0
            k2states = Range(k2min, k2max+1)
        
            # Single summation          
            for ik2 in k2states:
                if ik2 != n:
    #                sum_Vkn += V_ij(ik2,n)*Dagger(V_ij(ik2,n)) / (dE_ni(n,ik))
                    sum_Vkn += V_ij(ik2,n)*V_ij(n,ik2) / (dE_ni(n,ik2))
            
            total = sum_Vkn
            total_qa = qapply(total)
          
        # 3rd order perturbation to energy.    
        if order == 3:
            sum_Vnl_Vlk_Vkn = 0
            sum_Vnl = 0
            k2states = Range(k2min, k2max+1)
            lstates = k2states
            
            # First term: Double summation
            for ik in k2states:
                if ik != n:
                    for il in lstates:
                        if il != n:
                            sum_Vnl_Vlk_Vkn += V_ij(n,il)*V_ij(il,ik)*V_ij(ik,n) / (dE_ni(n,il)*dE_ni(n,ik))
            sum_Vnl_Vlk_Vkn_qa = qapply(sum_Vnl_Vlk_Vkn)
    
            # Second term: Single summation
            for il in lstates:
                if il != n:
                    sum_Vnl += -V_ij(n,il)*V_ij(il,n) / (dE_ni(n,il)**2)
            sum_Vnl = V_ij(n,n)*sum_Vnl
            sum_Vnl_qa = qapply(sum_Vnl)
            
            total = sum_Vnl_Vlk_Vkn + sum_Vnl
            total_qa = sum_Vnl_Vlk_Vkn_qa + sum_Vnl_qa
        
        if self.verbose:
            if order == 1:
                display(libsympy.Math(r"E_n^1=\left\langle\psi_n^0\left|H^{\prime}\right| \psi_n^0\right\rangle"))
                if type(psi0(n)) in (Ket, SHOKet):
                    libsympy.pprints(rf"E_n^({order})", total,
                                     self.output_style)
                else:
                    libsympy.pprints(rf"E_n^({order})", integral, 
                                     self.output_style)
            if order == 2:
                display(libsympy.Math(r"E_n^2=\sum_{m \neq n} \frac{\left|\left\langle\psi_m^0\left|H^{\prime}\right| \psi_n^0\right\rangle\right|^2}{E_n^0-E_m^0}"))
                libsympy.pprints(rf"E_n^({order})", total,
                                 self.output_style)
            if order == 3:
                display(libsympy.Math(r"todo write E_n^3=\sum_{m \neq n} \frac{\left|\left\langle\psi_m^0\left|H^{\prime}\right| \psi_n^0\right\rangle\right|^2}{E_n^0-E_m^0}"))
        
        res = Eq( var(rf"E_n^({order})"), total_qa)
        return(res)

#### ----> n^th order nondegenerate perturbation for wave function.
    def psin_ND_PT(self, order, psi0c, psi0, Hp, En0, 
                   k1min=None, k1max=None,
                   k2min=None, k2max=None,
                   k3min=None, k3max=None
                   ):
        if k1min is None: k1min = k1
        if k1max is None: k1max = k1
        if k2min is None: k2min = k2
        if k2max is None: k2max = k2
        if k3min is None: k3min = k3
        if k3max is None: k3max = k3
        """
        Parameters
        ----------
        order : TYPE
            DESCRIPTION.
        psi0 : TYPE
            DESCRIPTION.
        psi0c : TYPE
            DESCRIPTION.
        Hp : TYPE
            DESCRIPTION.
        En0 : TYPE
            DESCRIPTION.
        imin : TYPE
            DESCRIPTION.
        imax : TYPE
            DESCRIPTION.

        Returns
        -------
        |perturbed ket>

        res = oqmec.psin_ND_PT(3, psi0b, psi0k, Hp, En0, k1min=k1, k1max=k1, k2min=k2, k2max=k2, k3min=k3, k3max=k3)
        
        OLD CODE:
        =========            
        psi0  = |n0>, Unperturbed states, wavefunction or eigenket.
        psi0c = <m0|, Unperturbed states, dual (complex conjugate) of the 
                      wavefunction or eigenbra.
        Hp = perturbation term added to the Hamiltonian.
        En0 = Unperturbed eigen-energy value function.
        imin = 
        imax =
        
        total_even = 0
        nums = [1,2,3,4,5]
        s = [total_even := total_even+x for x in nums if x % 2 == 0] # > [2,6]
        
        total = 0
        indices = Range(n-2,n+3)
        s = [total := total+s2.subs({k:i}) for i in indices if i != n]
        s = [total := total+norm2_matrix_s2.subs({k:i}) for i in indices if i != n]
        
        
        for i in Range(imin, imax):
            if i != n:
                # if psi0 is not a wavefunction
                S = S + norm2_matrix_s2.subs({k:i}) / (En0(n).rhs-En0(i).rhs)
        """
        V_ij  = lambda i=i,j=j: qapply(psi0c(i)*qapply(Hp*psi0(j))) # <i0|V|j0> Application of qapply step by step gives result faster than multiplication.
        dE_ni = lambda n=n,i=i: (En0(n).rhs-En0(i).rhs)  # E_n^(0)-E_i^(0)
        
        # 1st order perturbation to wave function.
        if order == 1:
            total = 0
            k1states = Range(k1min, k1max+1)
            if type(psi0(n)) in (Ket, SHOKet):
                sum_list = [total := total + V_ij(ik1,n)*psi0(ik1)/(dE_ni(n,ik1)) for ik1 in k1states if ik1 != n]
                total_qa = total
            
            """
            OLD CODE
            ========
            total = 0
            matrix_s1 = psi0c(k)*Hp*psi0(n) # Braket case. <m|H'|n>
            matrix_s2 = qapply(matrix_s1)
            matrix_s3 = simplify(matrix_s2)
            indices   = Range(imin, imax+1)
            # sum(<m|H'|n>*|m0> / (En0-Em0), m!=n)
            # Iterate over i; symbolicly i=k.
            sum_list = [total := total + matrix_s3.subs({k:i})*psi0(i)/(En0(n).rhs-En0(i).rhs) for i in indices if i != n]
            res = Eq( var(r'\\psi_n^1'), total )
            """
            
            """
            total = 0
            k1states = Range(k1min, k1max+1)
            
            if type(psi0(n)) in (Ket, SHOKet):
                sum_list = [total := total + V_ij(ik1,n)*psi0(ik1)/(dE_ni(n,ik1)) for ik1 in k1states if i != n]
                total_qa = total
            """
        
        # 2nd order perturbation to wave function.            
        if order == 2:
            sum_Vkl_Vln = 0
            sum_Vkn_Vnn = 0
            sum_Vkn     = 0
            k1states = Range(k1min, k1max+1)
            k2states = Range(k2min, k2max+1)
            
            # First term: Double summation
            for ik1 in k1states:
                if ik1 != n:
                    for ik2 in k2states:
                        if ik2 != n:
                            sum_Vkl_Vln += V_ij(ik1,ik2)*V_ij(ik2,n)*psi0(ik1) / (dE_ni(n,ik1)*dE_ni(n,ik2))
                            sum_Vkl_Vln_qa = qapply(sum_Vkl_Vln)
        
            # Second term: Single summation
            for ik1 in k1states:
                if ik1 != n:
                    sum_Vkn_Vnn += -V_ij(ik1,n)*V_ij(n,n)*psi0(ik1) / (dE_ni(n,ik1)**2)
                    sum_Vkn_Vnn_qa = qapply(sum_Vkn_Vnn)
        
            # Third term: Single summation          
            for ik1 in k1states:
                if ik1 != n:
                    sum_Vkn += -S(1)/2*V_ij(n,ik1)*V_ij(ik1,n)*psi0(n) / (dE_ni(ik1,n)**2)
                    sum_Vkn_qa = qapply(sum_Vkn)
                   
            total = sum_Vkl_Vln + sum_Vkn_Vnn + sum_Vkn
            total_qa = sum_Vkl_Vln_qa + sum_Vkn_Vnn_qa + sum_Vkn_qa
        
        # 3rd order perturbation to wave function.  
        if order == 3:
            sum_Vk1k2_Vk2k3_Vk3n, sum_Vnn_Vk1k2_Vk2n, sum_Vnn_Vnn_Vk1n   = zeros(1,3)
            sum_Vnk2_Vnk2_Vk1n, sum_Vnk2_Vk2k1_Vk1n, sum_Vk2n_Vk1k2_Vnk1 = zeros(1,3)
            sum_Vk1_Vnk1_Vnn = 0
            k1states = Range(k1min, k1max+1)
            k2states = Range(k2min, k2max+1)
            k3states = Range(k3min, k3max+1)
            
        # First term 
            for ik1 in k1states:
                if ik1 != n:
                    for ik2 in k2states:
                        if ik2 != n:
                            for ik3 in k3states:
                                if ik3 != n:
                                    sum_Vk1k2_Vk2k3_Vk3n += -V_ij(ik1,ik2)*V_ij(ik2,ik3)*V_ij(ik3,n)*psi0(ik1) / (dE_ni(ik1,n)*dE_ni(n,ik2)*dE_ni(n,ik3))
                                    sum_Vk1k2_Vk2k3_Vk3n_qa = qapply(sum_Vk1k2_Vk2k3_Vk3n)
                    
        # Second term
            for ik1 in k1states:
                if ik1 != n:
                    for ik2 in k2states:
                        if ik2 != n:
                            sum_Vnn_Vk1k2_Vk2n += V_ij(n,n)*V_ij(ik1,ik2)*V_ij(ik2,n)*(1/dE_ni(n,ik1) + 1/dE_ni(n,ik2))*psi0(ik1) / (dE_ni(ik1,n)*dE_ni(n,ik2))
                            sum_Vnn_Vk1k2_Vk2n_qa = qapply(sum_Vnn_Vk1k2_Vk2n)
    
        # Third term
            for ik1 in k1states:
                if ik1 != n:
                    sum_Vnn_Vnn_Vk1n += -V_ij(n,n)*V_ij(n,n)*V_ij(ik1,n)*psi0(ik1) / (dE_ni(ik1,n)**3)
                    sum_Vnn_Vnn_Vk1n_qa = qapply(sum_Vnn_Vnn_Vk1n)
                    
        # Fourth term
            for ik1 in k1states:
                if ik1 != n:
                    for ik2 in k2states:
                        if ik2 != n:
                            sum_Vnk2_Vnk2_Vk1n += V_ij(n,ik2)*V_ij(ik2,n)*V_ij(ik1,n)*(1/dE_ni(n,ik1)+S(1)/2*dE_ni(n,ik2))*psi0(ik1) / (dE_ni(ik1,n)*dE_ni(n,ik2))
                            sum_Vnk2_Vnk2_Vk1n_qa = qapply(sum_Vnk2_Vnk2_Vk1n)
                            
        # Fifth term
            for ik1 in k1states:
                if ik1 != n:
                    for ik2 in k2states:
                        if ik2 != n:
                            sum_Vnk2_Vk2k1_Vk1n += -V_ij(n,ik2)*V_ij(ik2,ik1)*V_ij(ik1,n)*psi0(n) / (2*dE_ni(n,ik2)**2*dE_ni(n,ik1))
                            sum_Vnk2_Vk2k1_Vk1n_qa = qapply(sum_Vnk2_Vk2k1_Vk1n)
                            
        # Sixth term
            for ik1 in k1states:
                if ik1 != n:
                    for ik2 in k2states:
                        if ik2 != n:
                            sum_Vk2n_Vk1k2_Vnk1 += -V_ij(ik2,n)*V_ij(ik1,ik2)*V_ij(n,ik1)*psi0(n) / (2*dE_ni(n,ik2)**2*dE_ni(n,ik1))
                            sum_Vk2n_Vk1k2_Vnk1_qa = qapply(sum_Vk2n_Vk1k2_Vnk1)
                            
        # Seventh term
            for ik1 in k1states:
                if ik1 != n:
                    sum_Vk1_Vnk1_Vnn += V_ij(n,ik1)*V_ij(ik1,n)*V_ij(n,n)*psi0(n) / (dE_ni(n,ik1)**3)
                    sum_Vk1_Vnk1_Vnn_qa = qapply(sum_Vk1_Vnk1_Vnn)
                    
            total = sum_Vk1k2_Vk2k3_Vk3n + sum_Vnn_Vk1k2_Vk2n + sum_Vnn_Vnn_Vk1n + sum_Vnk2_Vnk2_Vk1n + sum_Vnk2_Vk2k1_Vk1n + sum_Vk2n_Vk1k2_Vnk1 + sum_Vk1_Vnk1_Vnn
            total_qa = sum_Vk1k2_Vk2k3_Vk3n_qa + sum_Vnn_Vk1k2_Vk2n_qa + sum_Vnn_Vnn_Vk1n_qa + sum_Vnk2_Vnk2_Vk1n_qa + sum_Vnk2_Vk2k1_Vk1n_qa + sum_Vk2n_Vk1k2_Vnk1_qa + sum_Vk1_Vnk1_Vnn_qa
        
            
        if self.verbose:
            if order == 1:
                if type(psi0(n)) in (Ket, SHOKet):
                    display(libsympy.Math(r"\psi_n^1=\sum_{m \neq n} \frac{\left\langle\psi_m^0\left|H^{\prime}\right| \psi_n^0\right\rangle}{\left(E_n^0-E_m^0\right)} \psi_m^0"))
                else:
                    libsympy.pprints(rf"E_n^({order})", integral, 
                                     self.output_style)
            
            if order == 2:
                display(libsympy.Math(r"""
                                      \psi_n^2  =  \sum_{k \neq n} \sum_{\ell \neq n}\left|k^{(0)}\right\rangle \frac{\left\langle k^{(0)}|V| \ell^{(0)}\right\rangle\left\langle\ell^{(0)}|V| n^{(0)}\right\rangle}{\left(E_n^{(0)}-E_k^{(0)}\right)\left(E_n^{(0)}-E_{\ell}^{(0)}\right)}
                                      -\sum_{k \neq n}\left|k^{(0)}\right\rangle \frac{\left\langle k^{(0)}|V| n^{(0)}\right\rangle\left\langle n^{(0)}|V| n^{(0)}\right\rangle}{\left(E_n^{(0)}-E_k^{(0)}\right)^2}
                                      - \frac{1}{2} \left|n^{(0)}\right\rangle \sum_{k \neq n} \frac{\left|\left\langle k^{(0)}|V| n^{(0)}\right\rangle\right|^2}{\left(E_n^{(0)}-E_k^{(0)}\right)^2}"""
                                      ))
                """                    
                libsympy.pprints("sum_Vkl_Vln", sum_Vkl_Vln, 
                                 "sum_Vkl_Vln_qa", sum_Vkl_Vln_qa,
                                 self.output_style)
                """
            
            if order == 3:
                display(libsympy.Math(r"todo E_n^3=\sum_{m \neq n} \frac{\left|\left\langle\psi_m^0\left|H^{\prime}\right| \psi_n^0\right\rangle\right|^2}{E_n^0-E_m^0}"))
            
            libsympy.pprints("Total", total,
                             self.output_style)
            
        class _psin_Equality(Equality):
            def _eval_simplify(self, **kwargs):
                return _psin_Equality(self.lhs, simplify(self.rhs), evaluate=False)

        res = _psin_Equality( Function(rf"\psi_n^({order})")(n), total_qa)
        return(res)

