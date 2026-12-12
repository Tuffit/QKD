"""Exact Majorana operator growth on the matched Experiment 013 release rail."""

import argparse
import csv
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_003_fermionic_access import even_monomial, norm_distance
from experiments.experiment_012_operators import adjoint, trace
from experiments.experiment_013_keyed import Bank, distance, product_distance
from experiments.experiment_011_verification import majority


MODELS=('SYK','quadratic','decoupled')
SEEDS=(7,1301,1302)
BUDGET=1000
PROBES=(('q0123',(0,1,2,3),1),('b03',(0,3),1),('b1213',(12,13),-1))
CLOCKS=(0.,.001,.025,.1,.25,.4,.575,1.,2.,3.4,4.475,5.,5.575,7.,9.,11.,14.25,14.75,16.,20.)


def mask(indices):
    return sum(1<<i for i in indices)


class CliffordBasis:
    """Hermitian Majorana words, represented as phased products X^x Z^z."""

    def __init__(self,majoranas):
        self.n=len(majoranas)
        self.d=len(majoranas[0].toarray())
        self.words=np.arange(1<<self.n)
        self.degree=np.array([j.bit_count() for j in range(len(self.words))])
        self.columns=np.arange(self.d)
        generators=[]
        for op in majoranas:
            g=np.sqrt(2)*op.toarray()
            x=int(np.argmax(abs(g[:,0])))
            phase=g[x,0]/abs(g[x,0])
            z=sum(1<<j for j in range(self.n//2) if (g[x^(1<<j),1<<j]/phase).real<0.)
            generators.append((x,z,phase))
        X=np.zeros(len(self.words),dtype=int)
        Z=np.zeros_like(X)
        raw=np.ones(len(X),dtype=complex)
        for w in range(1,len(self.words)):
            i=w.bit_length()-1
            prev=w^(1<<i)
            x,z,phase=generators[i]
            X[w]=X[prev]^x
            Z[w]=Z[prev]^z
            raw[w]=raw[prev]*phase*(-1)**int(int(Z[prev]&x).bit_count()%2)
        self.X,self.Z=X,Z
        self.phase=raw*(1j)**((self.degree*(self.degree-1)//2)%4)
        if len(np.unique(X*self.d+Z))!=self.d**2:
            raise ValueError('The Majorana representation is not a full Clifford basis')
        self.indices=np.bitwise_xor(self.columns[:,None],self.columns)

    def word(self,indices):
        w=mask(indices)
        signs=np.array([(-1)**((int(self.Z[w])&j).bit_count()%2) for j in self.columns])
        M=np.zeros((self.d,self.d),complex)
        M[self.columns^self.X[w],self.columns]=self.phase[w]*signs
        return M

    def coefficients(self,M):
        # At fixed X displacement the diagonal-sign coefficients are a
        # Walsh transform of M[j xor X,j]. No dense operator basis is stored.
        transformed=M[self.indices,self.columns].copy()
        for h in (1<<j for j in range(self.n//2)):
            stage=transformed.reshape(self.d,-1,2,h)
            left=stage[:,:,0,:].copy()
            right=stage[:,:,1,:].copy()
            stage[:,:,0,:]=left+right
            stage[:,:,1,:]=left-right
        return self.phase.conj()*transformed[self.X,self.Z]/self.d


def hs2(M):
    return float(np.vdot(M,M).real/len(M))


def commutator_weight(M,A):
    return hs2(M@A-A@M)/4


def one_body(basis,H):
    single=[basis.word((i,)) for i in range(basis.n)]
    generator=np.empty((basis.n,basis.n))
    error=0.
    for j,g in enumerate(single):
        derivative=-1j*(H@g-g@H)
        a=basis.coefficients(derivative)
        generator[:,j]=a[1<<np.arange(basis.n)].real
        error=max(error,float(np.max(abs(a[basis.degree!=1]))),float(np.max(abs(a.imag))))
    return generator,max(error,float(np.max(abs(generator+generator.T))))


def diagnostics(basis,amps,indices,bob,other_side):
    w=abs(amps)**2
    distribution=np.bincount(basis.degree,weights=w,minlength=basis.n+1)
    b=mask(bob)
    crossed=(basis.words&mask(other_side))!=0
    bcount=basis.degree[basis.words&b]
    pairs=list(combinations(bob,2))
    pair_weights=[float(w[((basis.words>>i)^(basis.words>>j))&1==1].sum()) for i,j in pairs]
    row={'size':float(distribution@np.arange(len(distribution))),
         'outside_initial_degree':float(w[basis.degree!=len(indices)].sum()),
         'weight_touching_opposite_side':float(w[crossed].sum()),
         'weight_touching_Bob_I':float(w[bcount>0].sum()),
         'weight_inside_Bob_I':float(w[(basis.words!=0)&((basis.words&b)==basis.words)].sum()),
         'mean_single_Bob_commutator':float(w@bcount/len(bob)),
         'mean_even_Bob_commutator':float(np.mean(pair_weights))}
    return row,distribution


def check_wedge(basis,generator,amps,indices,t,initial):
    k=len(indices)
    R=expm(t*generator)
    subsets=np.array(list(combinations(range(basis.n),k)))
    word_indices=(1<<subsets).sum(axis=1)
    determinants=np.linalg.det(R[subsets[:,:,None],np.asarray(indices)])
    return float(np.max(abs(amps[word_indices]-initial[mask(indices)]*determinants)))


def growth(bank,times,rows,checks):
    model=bank.p
    alg=model.regions['I']
    H=model.config.H.toarray()
    basis=CliffordBasis(model.majoranas)
    speed=hs2(H-np.eye(len(H))*np.trace(H)/len(H))**.5
    bandwidth=float(model.energies[-1]-model.energies[0])
    V=model.vectors
    gamma=basis.word((alg.indices[0],))
    pair=basis.word(tuple(alg.indices[:2]))
    if bank.kind=='quadratic':
        G,error=one_body(basis,H)
        checks['quadratic_generator']=max(checks.get('quadratic_generator',0.),error)
    for name,indices,direction in PROBES:
        side=range(8,16) if direction==1 else range(8)
        M=even_monomial(model.majoranas,indices).toarray()
        initial=basis.coefficients(M)
        norm=hs2(M)
        checks['initial_basis_word']=max(checks.get('initial_basis_word',0.),
            abs(abs(initial[mask(indices)])-1.),float(np.max(np.delete(abs(initial),mask(indices)))))
        orbital=adjoint(V)@M@V
        derivative=basis.coefficients(-1j*(H@M-M@H))
        rate=float(np.sum(abs(derivative[basis.degree!=len(indices)])**2))
        for t in times:
            p=np.exp(-1j*direction*t*model.energies)
            evolved=V@(p[:,None]*orbital*p[None,:].conj())@adjoint(V)
            coeff=basis.coefficients(evolved)
            stats,distribution=diagnostics(basis,coeff,indices,alg.indices,side)
            checks['parseval']=max(checks.get('parseval',0.),abs(float(distribution.sum())-norm))
            checks['Hermitian_coefficients']=max(checks.get('Hermitian_coefficients',0.),float(np.max(abs(coeff.imag))))
            checks['parity']=max(checks.get('parity',0.),float(distribution[1::2].sum()))
            if t==.575 and bank.seed==7:
                test_single=float(np.sum(abs(coeff[(basis.words&(1<<alg.indices[0]))!=0])**2))
                i,j=alg.indices[:2]
                test_pair=float(np.sum(abs(coeff[((basis.words>>i)^(basis.words>>j))&1==1])**2))
                error=max(abs(test_single-commutator_weight(evolved,gamma)),abs(test_pair-commutator_weight(evolved,pair)))
                checks['commutator_projection']=max(checks.get('commutator_projection',0.),error)
            if bank.kind=='quadratic':
                checks['quadratic_degree']=max(checks.get('quadratic_degree',0.),stats['outside_initial_degree'])
                if t in (.575,14.25):
                    checks['quadratic_wedge']=max(checks.get('quadratic_wedge',0.),
                        check_wedge(basis,G,coeff,indices,t*direction,initial))
            if bank.kind=='decoupled':
                checks['decoupled_opposite_support']=max(checks.get('decoupled_opposite_support',0.),
                    stats['weight_touching_opposite_side'])
            rows.append({'dynamics':bank.kind,'seed':bank.seed,'operator':name,
                'direction':'forward encoder' if direction==1 else 'backward receiver',
                'clock':t,'clock_times_rms_energy':t*speed,'rms_energy':speed,'bandwidth':bandwidth,
                'initial_off_degree_coefficient_t2':rate,**stats,
                **{f'degree_{j}':float(distribution[j]) for j in range(0,basis.n+1,2)}})


def readout(bank,times,rows):
    F=bank.force('reference')
    Q=bank.q_parts(0.)
    weights=[np.trace(q).real for q in Q]
    for t in times:
        D,gap=distance(*bank.hidden('reference',t),bank.checks)
        pad=bank.pad('reference',t)[:,0]
        pad_D=float(norm_distance(pad[0]-pad[1]))
        even_basis=bank.p.regions['I'].basis
        moments=[(len(word),trace(op.toarray(),pad[0]-pad[1])**2) for word,op in even_basis]
        second=sum(v for k,v in moments if k==2)
        fourth=sum(v for k,v in moments if k==4)
        late=float(np.einsum('bmj,m->bj',bank.force_prob('reference',t,F),weights).mean())
        rows.append({'dynamics':bank.kind,'seed':bank.seed,'clock':t,'pad_D_region_I':pad_D,
            'pad_D_region_II':float(norm_distance(np.diff(bank.pad('reference',t,'II')[:,0],axis=0)[0])),
            'pad_readout_degree2_squared_moments':second,'pad_readout_degree4_squared_moments':fourth,
            'hidden_secret_D_region_I':D,'passive_guess_upper_1000':.5+.5*product_distance(D,gap,BUDGET),
            'fixed_decode_1000':float(majority(late,BUDGET))})


def summary(growth_rows,readout_rows):
    result=[]
    for key in MODELS:
        rows=[r for r in growth_rows if r['dynamics']==key and r['seed']==7 and r['operator']=='q0123']
        curves=[r for r in readout_rows if r['dynamics']==key and r['seed']==7]
        start,end=(14.25,14.75) if key=='quadratic' else (4.475,5.575)
        get=lambda t:next(r for r in rows if r['clock']==t)
        result.append({'dynamics':key,'start':start,'end':end,
            'minimum_fixed_decode':min(r['fixed_decode_1000'] for r in curves if start<=r['clock']<=end),
            'early_size':get(.575)['size'],'early_off_degree':get(.575)['outside_initial_degree'],
            'release_off_degree':get(start)['outside_initial_degree'],
            'release_Bob_touch':get(start)['weight_touching_Bob_I'],
            'release_inside_Bob':get(start)['weight_inside_Bob_I'],
            'release_Bob_commutator':get(start)['mean_even_Bob_commutator'],
            'release_pad_D':next(r['pad_D_region_I'] for r in curves if r['clock']==start),
            'rms_energy':get(0.)['rms_energy'],'bandwidth':get(0.)['bandwidth']})
    return result


def write_table(output,name,rows):
    write_csv(output/f'experiment_015_{name}.csv',tuple(rows[0]),rows)


def run(output):
    output.mkdir(parents=True,exist_ok=True)
    checks={}
    sizes=[]
    reads=[]
    with (ROOT/'results'/'experiment_012_reproduction.csv').open(encoding='utf-8',newline='') as stream:
        archive={r['dynamics']:r for r in csv.DictReader(stream)}
    for seed in SEEDS:
        for name in (MODELS if seed==7 else MODELS[:2]):
            print(f'{name}, disorder seed {seed}',flush=True)
            bank=Bank(name,seed)
            times=sorted(set(CLOCKS)|set(np.linspace(0.,20.,81))) if seed==7 else [0.,.575,4.475,14.25]
            if seed==7 and name!='decoupled':
                times=sorted(set(times)|{float(t) for t in np.linspace(*bank.release,23)})
            growth(bank,times,sizes,checks)
            readout(bank,times,reads)
    results=summary(sizes,reads)
    for row in results:
        if row['dynamics']!='decoupled':
            error=abs(float(archive[row['dynamics']]['late_minimum'])-row['minimum_fixed_decode'])
            checks['archived_release']=max(checks.get('archived_release',0.),error)
    check_residuals(checks,1e-8)
    for name,rows in (('growth',sizes),('readout',reads),('summary',results)):
        write_table(output,name,rows)
    from experiments.experiment_015_outputs import save
    save(output,sizes,reads,results,checks)
    meta={'revision':repository_commit(),'seeds':SEEDS,'composite_preparations':BUDGET,
        'growth_rows':len(sizes),'readout_rows':len(reads),'validation':checks,
        'scope':'fixed 16-Majorana timed pad, reference state inputs, exact density reductions and infinite-temperature operator statistics'}
    (output/'experiment_015_metadata.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
