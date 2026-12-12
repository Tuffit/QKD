"""Primal and dual certificates for protected-custody measurements."""

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize_scalar

from experiments.experiment_012_operators import adjoint, extreme, hermitian, parity, trace


def psd(matrix, ceiling=None):
    values,vectors=np.linalg.eigh(hermitian(matrix))
    return (vectors*np.clip(values,0,ceiling))@adjoint(vectors)


def solve(problem,iterations=4500):
    problem.solve(solver='SCS',eps=5e-6,max_iters=iterations,warm_start=True)
    if problem.status not in (cp.OPTIMAL,cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f'SDP did not return a candidate certificate: {problem.status}')


class ConsistencySDP:
    """Optimize an accessible two-message verifier, with one or two forced blocks.

    With two blocks the effect measures the QET rail only. The opposite pad
    projector eigenspaces give two necessary and sufficient inequalities.
    All forced blocks here are in the voluntary-time frame.
    """

    def __init__(self,algebra,states,forced):
        self.algebra=algebra
        self.states=states
        self.forced=forced
        self.dim=algebra.dimension
        self.env=algebra.padded.environment
        self.full=self.dim*self.env
        self.sectors=[np.flatnonzero(parity(self.full)==j) for j in (0,1)]
        order=np.argsort(algebra.padded.indices)
        signs=algebra.padded.signs[order]
        self.effects=[cp.Variable((self.dim,self.dim),hermitian=True) for _ in states]
        self.target=cp.Parameter(nonneg=True)
        self.eps=cp.Variable(nonneg=True)
        self.completeness=sum(cp.real(cp.trace(A@S)) for A,S in zip(self.effects,states))>=self.target
        constraints=[self.completeness]
        self.inequalities={}
        for m,A in enumerate(self.effects):
            constraints.extend((A >> 0,np.eye(self.dim)-A >> 0))
            constraints.append(cp.multiply(~algebra.even_mask,A)==0)
            lifted=cp.multiply(signs[:,None]*signs,cp.kron(A,np.eye(self.env))[order,:][:,order])
            for j,F in enumerate(forced):
                for k,s in enumerate(self.sectors):
                    difference=F[np.ix_(s,s)]+self.eps*np.eye(len(s))-lifted[s,:][:,s]
                    row=cp.hermitian_wrap(difference) >> 0
                    self.inequalities[m,j,k]=row
                    constraints.append(row)
        self.problem=cp.Problem(cp.Minimize(self.eps),constraints)

    def fit(self,alpha):
        self.target.value=alpha
        # A feasible primal and a repaired dual certify the interval even when
        # this bounded iteration budget does not locate the exact optimum.
        solve(self.problem,iterations=900)
        A=[psd(x.value*self.algebra.even_mask,1.)*self.algebra.even_mask for x in self.effects]
        actual=sum(trace(x,r) for x,r in zip(A,self.states))
        correction=np.clip((alpha-actual)/(1-actual),0.,1.) if actual<alpha else 0.
        A=[(1-correction)*x+correction*np.eye(self.dim) for x in A]
        implemented=sum(trace(x,r) for x,r in zip(A,self.states))
        upper=max(0.,*(extreme(self.algebra.padded.embed(x)-F,parity(self.full))[0]
                       for x in A for F in self.forced))
        Z=np.zeros((len(A),len(self.forced),self.full,self.full),complex)
        for (m,j,k),constraint in self.inequalities.items():
            s=self.sectors[k]
            Z[m,j][np.ix_(s,s)]=psd(constraint.dual_value)
        raw_y=max(0.,float(self.completeness.dual_value))
        mass=float(np.trace(Z,axis1=2,axis2=3).real.sum())
        choices=[]
        for s in {max(1.,mass),max(.5,mass),max(.25,mass)}:
            z=Z/s
            def objective(y):
                return -dual_lower(self.algebra,self.states,self.forced,alpha,y,z)
            result=minimize_scalar(objective,bounds=(0.,max(2.,3.*raw_y)),method='bounded',options={'xatol':1e-8})
            for y in (result.x,raw_y,raw_y/s):
                choices.append((-objective(y),float(y),z))
        lower,y,Z=max(choices,key=lambda x:x[0])
        if upper>alpha:
            upper=alpha
            A=[alpha*np.eye(self.dim) for _ in A]
            implemented=alpha
        if lower>upper+1e-8:
            raise RuntimeError('Primal and dual certificates disagree')
        return tuple(A),{'alpha':alpha,'honest_accept':implemented,'epsilon_lower':max(0.,lower),
                         'epsilon_upper':upper,'primal_dual_gap':upper-max(0.,lower),
                         'solver_status':self.problem.status,'solver_objective':float(self.problem.value)},(y,Z)


def dual_lower(algebra,states,forced,alpha,y,Z):
    """Evaluate a feasible dual after eliminating the compact box multipliers."""
    penalty=0.
    for z, S in zip(Z,states):
        penalty+=sum(trace(Zj,F) for Zj,F in zip(z,forced))
        remainder=hermitian(y*S-algebra.restriction(sum(z)))
        penalty+=float(np.maximum(0.,np.linalg.eigvalsh(remainder)).sum())
    return float(y*alpha-penalty)


def steering_binding(effects):
    """Separate instruments, common density, and an explicit abort per claim."""
    shape=effects[0][0].shape
    dimension=shape[0]
    rho=cp.Variable(shape,hermitian=True)
    states=[[cp.Variable(shape,hermitian=True) for _ in range(len(group)+1)] for group in effects]
    sums=[sum(group)==rho for group in states]
    normalization=cp.real(cp.trace(rho))==1.
    constraints=[normalization,*sums,*(S >> 0 for group in states for S in group)]
    objective=sum(cp.real(cp.trace(E@S)) for rows,group in zip(effects,states) for E,S in zip(rows,group))
    problem=cp.Problem(cp.Maximize(objective),constraints)
    solve(problem)
    density=psd(rho.value)
    density/=np.trace(density).real
    vals,V=np.linalg.eigh(density)
    root=(V*np.sqrt(np.maximum(0.,vals)))@adjoint(V)
    instruments=[]
    for group in states:
        positive=[psd(S.value) for S in group]
        s,W=np.linalg.eigh(sum(positive))
        inv=(W/np.sqrt(np.maximum(s,1e-9)))@adjoint(W)
        S=[hermitian(root@inv@A@inv@root) for A in positive[:-1]]
        instruments.append(S+[hermitian(density-sum(S))])
    accept=[sum(trace(E,S) for E,S in zip(row,group)) for row,group in zip(effects,instruments)]
    Ys=[]
    for equality,row in zip(sums,effects):
        Y=hermitian(equality.dual_value)
        shift=max(0.,*(extreme(E-Y)[0] for E in (*row,np.zeros(shape))))
        Ys.append(Y+shift*np.eye(dimension))
    upper=min(1.,max(0.,extreme(sum(Ys))[0]-1.))
    lower=max(0.,sum(accept)-1.)
    if lower>upper+1e-7:
        raise RuntimeError('Steering certificates disagree')
    return {'lower':lower,'upper':upper,'gap':upper-lower,'p0':accept[0],'p1':accept[1],
            'status':problem.status,'sigma_sum_residual':max(float(np.max(abs(sum(s)-density))) for s in instruments),
            'sigma_psd_residual':max(0.,*(-float(np.linalg.eigvalsh(x)[0]) for s in instruments for x in s))},(density,instruments,Ys)


def process_sdp(blocks):
    """One coherent occupation probe, followed by a final occupation readout.

    The Gram matrix ranges over all two pointer states of unit norm. Conditional
    binary memory effects are bounded by this Gram matrix. This fixes the two
    mode access times and does not permit operations that exchange occupations.
    """
    G=cp.Variable((2,2),hermitian=True)
    X=[cp.Variable((2,2),hermitian=True) for _ in blocks]
    normalization=cp.real(cp.diag(G))==1
    upper=[cp.hermitian_wrap(G-x) >> 0 for x in X]
    problem=cp.Problem(cp.Maximize(sum(cp.real(cp.trace(x@d)) for x,d in zip(X,blocks))),
                       [normalization,*upper,*(x >> 0 for x in X)])
    solve(problem)
    # Reconstruct a feasible pointer Gram matrix and memory effects.
    g=G.value[0,1]
    g/=max(1.,abs(g))
    gram=np.array([[1,g],[g.conjugate(),1]])
    value,V=np.linalg.eigh(gram)
    root=(V*np.sqrt(np.maximum(0.,value)))@adjoint(V)
    inv=(V/np.sqrt(np.maximum(1e-12,value)))@adjoint(V)
    choices=[root@psd(inv@x.value@inv,1.)@root for x in X]
    lo=sum(trace(x,d) for x,d in zip(choices,blocks))
    # Any upper multiplier Y_y >= Delta_y,0 is valid. The maximum of
    # Tr(G sum_y Y_y) at unit diagonal is trace(Y)+2|Y_01|.
    dual=[]
    for c,d in zip(upper,blocks):
        dual.append(psd(c.dual_value))
    variants=[]
    for factor in (.5,1.,2.):
        feasible=[factor*Y+max(0.,extreme(d-factor*Y)[0])*np.eye(2) for d,Y in zip(blocks,dual)]
        Y=sum(feasible)
        variants.append((float(np.trace(Y).real+2*abs(Y[0,1])),feasible))
    hi,dual=min(variants,key=lambda x:x[0])
    hi=min(1.,hi)
    return {'P_guess_lower':.5+.5*lo,'P_guess_upper_restricted':.5+.5*hi,
            'primal_dual_gap':.5*(hi-lo),'solver_status':problem.status},(gram,choices,dual)
