"""Independent dual-rail clocks, full-space checks and exact admission accounting."""
from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import reduce
from itertools import product
from math import asin, comb, exp, expm1, fsum, log, log1p, pi, sin, cos, sqrt
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

EPS = .02
T = 32*pi
CODES = ('uncoded','hamming4')


def high_precision(M):
    # Machin series and log/exp fractional power with guard digits.
    with localcontext() as ctx:
        ctx.prec = 90
        def atan(x):
            term = x
            total = D(0)
            for i in range(100):
                total += term/(2*i+1)
                term *= -x*x
            return total
        release = 32*(16*atan(D(1)/5)-4*atan(D(1)/239))
        hide = 64*((D('0.01')/M).ln()/63).exp()
        return hide,release,release-hide


def passive(p,M):
    if M==0 or p==0:
        return 0.
    return 1. if p==1 else -expm1(M*log1p(-p))


def clocks(M):
    if M<=0:
        raise ValueError('Use a positive distance for a finite crossing time')
    passive_end = 64*asin(exp(log(-expm1(log1p(-EPS)/M))/126))
    return dict(passive=passive_end,quadratic=64*exp(log(EPS/(2*M))/63),
                general=16*exp(log(EPS/M)/63))


def transfer(t):
    return sin(t/64)**126


def reliable(code,p):
    if code=='uncoded':
        return p**257
    def success(n):
        return fsum(comb(n,i)*(1-p)**i*p**(n-i) for i in range(4))
    return success(8)**64*success(5)


def first95(code,r):
    threshold = -expm1(log(.05)/r)
    return brentq(lambda t:reliable(code,transfer(t))-threshold,0,T,xtol=1.e-13)


def fock(L,rows,check):
    """Build local two-level lowering matrices using explicit Jordan-Wigner strings."""
    w = .5/max(sqrt(j*(L-j)) for j in range(1,L))
    Z,I = np.diag([1.,-1.]),np.eye(2)
    lower = np.array([[0.,1.],[0.,0.]])
    c = [reduce(np.kron,[Z]*j+[lower]+[I]*(2*L-j-1)) for j in range(2*L)]
    H = np.zeros_like(c[0])
    for j in range(1,L):
        J = w*sqrt(j*(L-j))
        x = sum(c[i].T@c[i+2] for i in (2*j-2,2*j-1))
        V = J*(x+x.T)
        spectrum = np.linalg.eigvalsh(V)
        measured = max(abs(spectrum))
        check('full_link',abs(measured-2*J))
        rows.append(dict(L=L,bond=j,dimension=len(H),J=J,minimum=spectrum[0],maximum=spectrum[-1],
                         norm=measured,predicted=2*J,extremal_multiplicity=sum(abs(spectrum-measured)<1e-12)))
        H += V
    encoded = np.column_stack([a.T[:,0] for a in c[:2]])
    for fraction in (.1,.5,.85,1.,2.):
        U = expm(-1j*pi*fraction*H/(2*w))
        p = sin(pi*fraction/2)**(2*L-2)
        def terminal(v):
            A = v.reshape(-1,4)
            return A.T@A.conj()
        rho = [terminal(v) for v in (U@encoded).T]
        for M in (1,2,3):
            diff = reduce(np.kron,[rho[0]]*M)-reduce(np.kron,[rho[1]]*M)
            D_obs = sum(abs(np.linalg.eigvalsh(diff)))/2
            check('passive_full_Fock_M'+str(M),abs(D_obs-passive(p,M)))
        if fraction==1:
            check('many_body_mirror',np.linalg.norm(U@c[0].T@U.conj().T-(-1j)**(L-1)*c[-2].T,2))


def physics(data,check,read,dimensions):
    for L in (2,3,4):
        fock(L,data['fock'],check)
    for L in (2,3,4,8,16,32,64):
        hops = np.sqrt(np.arange(1,L)*np.arange(L-1,0,-1))
        w = .5/max(hops)
        H = np.diag(w*hops,1)+np.diag(w*hops,-1)
        mirror = pi/(2*w)
        source,terminal = [],[]
        for scale in (1,2):
            state = expm(-1j*mirror*scale*H)[:,0]
            source.append(abs(state[0])**2)
            terminal.append(abs(state[-1])**2)
        check('arrival_revival',max(source[0],terminal[1],abs(1-terminal[0]),abs(1-source[1])))
        if L%2==0:
            check('even_clock',abs(mirror-pi*L/2))
        data['normalization'].append(dict(L=L,omega_energy=w,peak_single_hop=.5,g_max=1,
            T_in_hbar_over_gmax=mirror,Jmax_T_over_hbar=mirror/2,omega_T_over_hbar=w*mirror,
            angular_rotation_2omega_T_over_hbar=2*w*mirror,source_at_T=source[0],terminal_at_T=terminal[0],
            source_at_2T=source[1],terminal_at_2T=terminal[1]))
    for r in read('017_certified'):
        from math import factorial
        d = int(r['distance'])
        pred = (EPS*factorial(d)/int(r['copies']))**(1/d)/(2*float(r['g']))
        check('017_uniform',abs(pred-float(r['time'])))
    single = clocks(1)
    for r in read('018_timing'):
        if r['model']=='engineered PST' and r['length']=='64' and r['copies']=='1':
            for key,field in (('passive','passive_endpoint'),('general','certified_edge'),
                              ('quadratic','certified_quadratic')):
                check('018_'+key,abs(single[key]-float(r[field])))
    for r in read('023_strategies'):
        if r['model']=='018 quadratic bulk':
            data['achieved'].append(dict(r,source='023 finite strategy, archived'))
    for r in read('022_resources'):
        L = 64
        name,code,K,a = r['config'],r['code'],int(r['K']),int(r['a'])
        R = K-a
        n,h = dimensions[code]
        M = h*R
        bounds = clocks(M)
        t95 = first95(code,R)
        fields = dict(T_hide=bounds['quadratic'],T_complete95=t95,T_release=T,
                      chains=n*K,bob_complex_modes=2*n*R,bob_majoranas=4*n*R,protected_complex_modes=126*n*R)
        for field,value in fields.items():
            check('022_'+field,abs(value-float(r[field])))
        data['access'].append(dict(config=name,code=code,K=K,a=a,R=R,L=L,n=n,diameter=h,
            bob_cells_per_chain=1,bob_modes_per_chain=2,bob_majoranas_per_chain=4,
            protected_cells_per_chain=63,protected_retained_cells=63*n*R,retained_chains=n*R,
            M_worst=M,all_K_M_conservative=K*h,all_K_transport_budget=clocks(K*h)['quadratic'],
            effective_exposure_before_start=0,**fields))
    for name,M in [('one',1),('A',3*dimensions['uncoded'][1]),('B',3*dimensions['hamming4'][1])]:
        bounds = clocks(M)
        for label,endpoint in bounds.items():
            actual = dict(passive=passive(transfer(endpoint),M),general=M*(endpoint/16)**63,
                          quadratic=2*M*(endpoint/64)**63)[label]
            check('threshold_'+label,abs(actual-EPS))
        data['certificates'].append(dict(config=name,M=M,epsilon=EPS,**bounds,
            **{k+'_fraction':v/T for k,v in bounds.items()},release=T,
            passive_minus_quadratic=bounds['passive']-bounds['quadratic'],
            coverage_gap_pp=100*(bounds['passive']-bounds['quadratic'])/T,
            passive_at_quadratic=passive(transfer(bounds['quadratic']),M)))
        hi,end,gap = high_precision(M)
        root = brentq(lambda t:2*M*(t/64)**63-EPS,0,T,xtol=1.e-13)
        check('precision',max(abs(float(hi)-root),abs(float(hi)-bounds['quadratic'])))
        for step in (1.,.1,.01,.001):
            grid = np.arange(int(T/step)+1)*step
            index = np.flatnonzero(2*M*(grid/64)**63>EPS)[0]
            data['time_grid'].append(dict(config=name,M=M,hide_decimal=str(hi),release_decimal=str(end),
                gap_decimal=str(gap),root=root,spacing=step,last_pass=grid[index-1],first_fail=grid[index],
                sampled_gap=T-grid[index-1],grid_shortfall=float(hi)-grid[index-1]))
    for t in np.linspace(0,2*T,1001):
        p = transfer(t)
        data['curves'].append(dict(t=t,source=cos(t/64)**126,terminal=p,**{
            label+'_'+k:v for label,M in [('one',1),('A',3*dimensions['uncoded'][1]),
                                          ('B',3*dimensions['hamming4'][1])] for k,v in
            dict(passive=passive(p,M),general=min(1.,M*(t/16)**63),
                 quadratic=min(1.,2*M*(t/64)**63)).items()}))


def repeat_risk(C,N):
    with localcontext() as ctx:
        ctx.prec = 85
        survive = (D(C-1)/C)**N
        return str(1-survive),str(survive)


def budgets(data,check,read,dimensions):
    archive = {(r['code'],int(r['K']),int(r['a'])):r for r in read('021_budgets')}
    for K in (8,16,24,32,64,132):
        for a in range(1,K):
            R = K-a
            C = comb(K,a)
            for code,(n,h) in dimensions.items():
                hide = clocks(R*h)['quadratic']
                data['budgets'].append(dict(K=K,a=a,retained=R,code=code,binomial=C,
                    joint_bound=1/C,joint_exact=f'1/{C}',M=R*h,hide=hide,
                    scheduled_honest_recovery=1,first95=first95(code,R),
                    independent_example_accept=.9999**a,independent_example_no_recovery=f'1e-{4*R}',
                    prepared_chains=K*n,retained_chains=R*n,cells=K*n*64,complex_modes=K*n*128,
                    majoranas=K*n*256,audit_reads=2*a*n,terminal_reads=2*R*n))
                old = archive.get((code,K,a))
                if old:
                    check('021_budget',max(abs(hide-float(old['certified_post'])),abs(1/C-float(old['ideal']))))
            for N in (1,10,100,1000,1000000):
                risk,survival = repeat_risk(C,N)
                data['repeated'].append(dict(K=K,a=a,sessions=N,joint=1/C,
                    adaptive_union_exact=str(min(Fraction(1),Fraction(N,C))),adaptive_union=min(1,N/C),
                    independent=risk,independent_survival=survival,conditional_saturator=1))
    for row in data['budgets']:
        def dominates(o):
            return (o['code']==row['code'] and o['prepared_chains']<=row['prepared_chains']
                    and o['binomial']>=row['binomial'] and o['M']<=row['M']
                    and o['scheduled_honest_recovery']>=row['scheduled_honest_recovery']
                    and (o['binomial']>row['binomial'] or o['M']<row['M'] or
                         o['prepared_chains']<row['prepared_chains']))
        better = [x for x in data['budgets'] if dominates(x)]
        row['pareto_fixed_K'] = not any(x['K']==row['K'] for x in better)
        row['pareto_across_K'] = not better
        check('pareto_ideal',int(row['pareto_fixed_K']!=(2*row['a']>=row['K'])))
