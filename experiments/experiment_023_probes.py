"""Falsification searches on small spaces. No original simulators are used."""
from itertools import combinations
from math import comb, factorial, pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.optimize import differential_evolution

from experiments.experiment_023_reference import (
    audit_bounds, distance, fock, joint_effect, parity_masks, profile, reduce_output, tensor,
)


def norm(matrix):
    return float(np.linalg.norm(matrix,ord=2))


def positive_max(matrix):
    return float(np.linalg.eigvalsh(matrix)[-1])


def outer(v):
    return np.outer(v,v.conj())


def physical_checks(data,check):
    for L in (2,3,4):
        parts,states,create,omega = fock(L)
        H = sum(parts)
        T = pi/(2*omega)
        U = expm(-1j*T*H)
        g = [norm(x) for x in parts]
        check('bond_norm',np.max(abs(np.array(g)-2*profile(L)[1])))
        check('mirror_unitarity',norm(U.conj().T@U-np.eye(len(U))))
        # Use both occupation factors. This also tests backgrounds of the wrong parity.
        N = [a@a.T for a in create]
        I = np.eye(len(U))
        for bit in (0,1):
            P = outer(states[:,bit])
            source = N[bit]@(I-N[1-bit])
            output = N[-2+bit]@(I-N[-1-bit])
            pulled = U.conj().T@output@U
            failure = I-pulled
            pp = norm(P@failure@P)
            order = positive_max(failure-(I-P))
            full = norm(pulled-source)
            check('PFP',pp)
            check('F_below_Q',max(0.,order))
            check('full_Fock_mirror',full)
            check('extra_excitations',abs(norm(source-P)-1))
            check('forward_creator',norm(U@create[bit]@U.conj().T-(-1j)**(L-1)*create[-2+bit]))
            t = .82*T
            v = expm(-1j*t*H)@states[:,bit]
            drift = float(1-np.vdot(v,output@v).real)
            check('imperfect_capture',abs(drift-(1-np.sin(omega*t)**(2*(L-1)))))
            data['fock'].append(dict(L=L,bit=bit,dimension=len(H),max_bond_norm=max(g),
                PFP=pp,lambda_max_F_minus_Q=order,mirror_residual=full,
                source_rank=int(np.trace(source)),full_rank=1,source_vs_full_norm=norm(source-P),
                failure_at_082_mirror=drift))
        for fraction in (.03,.15,.34,.78):
            t = fraction*T
            evolved = expm(-1j*t*H)@states
            D = distance([reduce_output(v,4) for v in evolved.T])
            check('passive_from_full_Fock',abs(D-np.sin(omega*t)**(2*(L-1))))
            cut = expm(-1j*t*(H-parts[-1]))
            c0 = cut@create[0]@cut.conj().T
            comm = norm(parts[-1]@c0-c0@parts[-1])
            last = create[-4][:,0]@cut@states[:,0]
            check('removed_link_commutator',abs(comm-abs(last)*g[-1]/2))
    # A path with nonoverlapping pulses tests the order of integration.
    parts,states,_,_ = fock(3)
    dt = .25
    for description,order in (('forward',(0,1)),('reverse',(1,0))):
        final = expm(-1j*dt*parts[order[1]])@expm(-1j*dt*parts[order[0]])@states
        D = distance([reduce_output(v,4) for v in final.T])
        ordered = 4*dt**2 if order==(0,1) else 0.
        check('ordered_envelopes',max(0.,D-ordered))
        check('time_order_direction',abs(D-(np.sin(dt/2)**4 if order==(0,1) else 0.)))
        data['strategies'].append(dict(model='017 ordered pulses',strategy=description,L=3,copies=1,
            time=2*dt,observed=D,bound=ordered,trials=1,scope='in scope'))
    # Deliberate support violation, implemented as an immediate source read.
    source = [reduce_output(v.reshape(4,-1).T,4) for v in states.T]
    data['strategies'].append(dict(model='017/018 bypass',strategy='retained source visible',L=3,copies=1,
        time=0.,observed=distance(source),bound=0.,trials=1,scope='outside access model'))
    check('source_access_control',abs(distance(source)-1.))
    # Spin instances approach the leading constants in 017 as t -> 0.
    X = np.array([[0.,1.],[1.,0.]])
    Z = np.diag([1.,-1.])
    Y = -1j*Z@X
    I2 = np.eye(2)
    inputs = np.eye(8)[:,[0,4]]
    for model,H,depth in (('017 ordered local path',tensor([Z,X,I2])+tensor([I2,Y,X]),2),
                          ('isolation direct perturbation',tensor([Z,I2,X]),1)):
        for t in (.001,.1):
            V = expm(-1j*t*H)
            reduced = [reduce_output(v,2) for v in (V@inputs).T]
            D = distance(reduced)
            bound = (2*t)**depth/factorial(depth)
            prediction = np.sin(sqrt(2)*t)**2 if depth==2 else np.sin(2*t)
            check('leading_constant',abs(D-prediction))
            check('spin_bound',max(0.,D-bound))
            check('scalar_shift',abs(distance([reduce_output(v,2) for v in
                    (expm(-1j*t*(H+130*np.eye(8)))@inputs).T])-D))
            data['strategies'].append(dict(model=model,strategy='opposite Z inputs',L=3,copies=1,
                time=t,observed=D,bound=bound,trials=1,
                scope='in scope' if depth==2 else 'perturbation bound only'))


def even_haar(rng,n_modes,memory=1):
    sectors = np.repeat(parity_masks(n_modes),memory)
    U = np.zeros((len(sectors),)*2,complex)
    for parity in (0,1):
        idx = np.flatnonzero(sectors==parity)
        shape = (len(idx),)*2
        q,r = np.linalg.qr(rng.normal(size=shape)+1j*rng.normal(size=shape))
        U[np.ix_(idx,idx)] = q*np.exp(1j*np.angle(r.diagonal()))
    return U


def boundary_search(data,rng,check):
    """Two pulses with a neutral qubit, a retained outcome, and conditional feedback."""
    for L,M,ref,paired in ((2,1,1,False),(3,1,1,False),(2,2,0,False),(3,1,0,True)):
        links,initial,create,w = fock(L,M,ref)
        H = sum(links)
        if paired:
            pair = create[2]@create[3]
            H += .91*(pair+pair.T)
        b = 2*M+ref
        B = 2**b
        dim = len(H)
        cell = dim//B
        # Fermionic spectators are in the boundary. The final qubit is neutral.
        init = np.zeros((dim,2,2),complex)
        init[:,0,:] = initial
        d = L-1
        factor = M*4**d if paired else 2*M
        t = (.33/factor)**(1/d)/w
        bound = factor*(w*t)**d
        if paired:
            bound = M*(2*t)**d*np.prod([norm(a) for a in links])/factorial(d)
        U = expm(-1j*t*H/3)
        def drift(v):
            return (U@v.reshape(dim,-1)).reshape(cell,2*B,2)
        def pulse(W,v):
            return np.einsum('ij,kjl->kil',W,v)
        def score(v):
            return distance([reduce_output(v[:,:,i],2*B) for i in (0,1)])
        mid = drift(init)
        identity = np.eye(2*B)
        # Projectors resolve one output occupation. A neutral coherent memory survives each branch.
        selector = np.repeat(np.arange(B)&1,2)
        def evaluate(first,second):
            v = pulse(first,mid)
            branches = [drift(pulse(control,drift(v*(selector==i)[None,:,None])))
                        for i,control in enumerate(second)]
            normalization = np.sum([np.sum(abs(x)**2,axis=(0,1)) for x in branches],axis=0)
            check('branch_trace',np.max(abs(normalization-1)))
            return sum(score(x) for x in branches)
        models = [('passive',score(drift(drift(mid))),1),('projective',evaluate(identity,[identity]*2),1)]
        values = []
        nonconserving = []
        for trial in range(160):
            first = even_haar(rng,b,2)
            feedback = [even_haar(rng,b,2) for _ in range(2)]
            values.append(evaluate(first,feedback))
            v = pulse(first,mid).reshape(dim,2,2)
            wrong_number = [i for i in range(dim) if i.bit_count()!=M]
            nonconserving.append(float(np.sum(abs(v[wrong_number,:,0])**2)))
        models.append(('joint even pulses, coherent memory and adaptive readout',max(values),len(values)))
        if not paired and M==1:
            # A number-changing two-mode rotation, a phase on the pair, and
            # outcome-dependent second pulses. Search beyond the random trials.
            def control(angle,phase):
                a = np.eye(B,dtype=complex)
                c,s = np.cos(angle),np.sin(angle)
                for k in range(B//4):
                    idx = [k,k+3*(B//4)]
                    a[np.ix_(idx,idx)] = [[c,-s],[s*np.exp(1j*phase),c*np.exp(1j*phase)]]
                return np.kron(a,np.eye(2))
            def loss(x):
                return -evaluate(control(*x[:2]),[control(*x[2:4]),control(*x[4:])])
            opt = differential_evolution(loss,[(-pi,pi)]*6,maxiter=12,popsize=5,polish=True,
                                         seed=int(rng.integers(2**31)),tol=1e-8)
            models.append(('optimized pair rotations and feedback',-opt.fun,opt.nfev))
        for name,D,tries in models:
            check('active_distance',max(0.,D-bound))
            data['strategies'].append(dict(model='017 pairing in protected bulk' if paired else '018 quadratic bulk',
                L=L,copies=M,time=t,strategy=name,trials=tries,observed=D,bound=bound,
                max_off_input_number_weight=max(nonconserving) if tries==160 else None,
                fermionic_reference_modes=ref,scope='017 only' if paired else 'in scope',
                optimizer_converged=bool(opt.success) if name.startswith('optimized') else None))
        check('number_changing_search',float(max(nonconserving)<.01))


def quantum_admission(data,rng,check):
    for K in (2,3,4,5,6):
        pairs = []
        for _ in range(K):
            z = rng.normal(size=2)+1j*rng.normal(size=2)
            p = z/np.linalg.norm(z)
            pairs.append((p,np.array([-p[1].conjugate(),p[0].conjugate()])))
        for a in range(1,K):
            patterns = []
            accept = np.zeros((2**K,)*2,complex)
            for chosen in combinations(range(K),a):
                patterns.append(tensor([pair[int(j not in chosen)] for j,pair in enumerate(pairs)]).ravel())
                accept += tensor([outer(p) if j in chosen else np.eye(2) for j,(p,q) in enumerate(pairs)])
            count = comb(K,a)
            B = np.column_stack(patterns)
            G = B.conj().T@B
            check('disjoint_patterns',norm(G-np.eye(count)))
            avg = B@B.conj().T/count
            maximum = positive_max(avg)
            check('audit_spectrum',abs(maximum-1/count))
            sat = (patterns[0]+1j*patterns[-1])/sqrt(2)
            good = tensor([p for p,q in pairs]).ravel()
            # Alice's purifying flag is the column index, partial trace = V V*.
            purification = np.column_stack([good,sat])/sqrt(2)
            for case,rho in (('targeted product',outer(patterns[0])),('coherent',outer(sat)),
                             ('private flag',purification@purification.conj().T),
                             ('refuse on good flag',outer(sat)/2)):
                p = np.trace(rho@accept).real/count
                q = np.trace(rho@avg).real
                if case in ('targeted product','coherent'):
                    check('audit_saturation',abs(q-1/count))
                if case!='private flag':
                    check('conditional_failure_one',abs(q/p-1))
                data['admission'].append(dict(K=K,a=a,strategy=case,exact_fraction=f'1/{count}',
                    maximum=maximum,accept=p,joint=q,conditional=q/p))
    # Pure classical fixed-label ideal protocol, all 56 challenge choices.
    all_sets = list(combinations(range(8),5))
    # Enumerate every admissible subset and every binary good/bad pattern.
    for bits in range(256):
        good = {j for j in range(8) if bits>>j&1}
        hits = sum(good==set(subset) for subset in all_sets)
        check('primary_joint',abs(hits/len(all_sets)-int(len(good)==5)/56))


def noise_search(data,rng,check):
    P = np.diag([1.,0.])
    Q = np.eye(2)-P
    def pure(theta,phi):
        return outer(np.array([np.cos(theta),np.sin(theta)*np.exp(1j*phi)]))
    for K,a in ((2,1),(3,1),(4,2)):
        for alpha,eta in ((.0001,.0001),(.03,.07),(.15,.3)):
            bound = audit_bounds(K,a,alpha,eta)['proven']
            def objective(x):
                E = pure(np.arcsin(alpha)*x[0],0.)
                F = pure(pi/2-np.arcsin(sqrt(eta))*x[1],x[2])
                return -positive_max(joint_effect(K,a,E,F))
            opt = differential_evolution(objective,[(0,1),(0,1),(-pi,pi)],maxiter=10,popsize=5,
                                         seed=int(rng.integers(2**31)),polish=True)
            full_rank = []
            for _ in range(48):
                # Convex mixtures create full-rank contractions and coherent cross blocks.
                E = (1-alpha)*P+alpha*pure(*rng.uniform(0,pi,2))
                F = pure(pi/2-rng.random()*np.arcsin(sqrt(eta)),rng.uniform(0,2*pi))
                F = .9*F+.1*rng.random()*Q
                check('effect_calibration',max(0.,norm(E-P)-alpha,F[0,0].real-eta))
                check('root_order',max(0.,positive_max(F-Q)-sqrt(eta)))
                for v in (.0001,.04,.8,5.):
                    check('Young_order',max(0.,positive_max(F-eta*(1+1/v)*P-(1+v)*Q)))
                full_rank.append(positive_max(joint_effect(K,a,E,F)))
            check('joint_noisy_order',max(0.,max(full_rank)-bound,-opt.fun-bound))
            check('root_sharp',abs(positive_max(pure(np.arccos(sqrt(eta)),0)-Q)-sqrt(eta)))
            data['effects'].append(dict(K=K,a=a,alpha=alpha,eta=eta,majorant=bound,
                random_trials=len(full_rank),max_random=max(full_rank),
                search_evaluations=opt.nfev,optimized_witness=-opt.fun,optimizer_converged=bool(opt.success),
                scope='heuristic lower witnesses only'))
