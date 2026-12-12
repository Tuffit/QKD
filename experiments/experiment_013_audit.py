"""Reproduce the Experiment 012 collective bound and audit a saved SDP."""

import csv
import json

import numpy as np

from experiments.experiment_002_temporal_commitment import ROOT
from experiments.experiment_009_physics import certified_prefix
from experiments.experiment_011_physics import PhysicalModel
from experiments.experiment_012_operators import Deposited, extreme
from experiments.experiment_012_operator_consistency import transcript_rows
from experiments.experiment_012_sdp import dual_lower


def audit(model, output):
    source=ROOT/'results'
    deposit=Deposited(model,'D')
    results={'transcript_attacks':[]}
    transcript_rows(deposit,.575,results)
    observed=next(r for r in results['transcript_attacks'] if r['copies']==1000 and r['access']=='all_accessible')
    with (source/'experiment_012_transcript_attacks.csv').open(newline='') as stream:
        archived=next(r for r in csv.DictReader(stream) if (r['dynamics'],r['candidate'],r['copies'],r['clock'],r['access'])
                      ==('SYK','D','1000','0.575','all_accessible'))
    fields=('accessible_CQ_D_upper','forced_correct_honest','crossed_accept_lower','binding_violation_lower','consistency_epsilon_lower')
    discrepancies={key:abs(float(archived[key])-observed[key]) for key in fields}
    with (source/'experiment_012_frontier.csv').open(newline='') as stream:
        sdp=next(r for r in csv.DictReader(stream) if r['key']=='SYK_D_0.575_sdp_0.95_0')
    with np.load(source/'experiment_012_certificates.npz',allow_pickle=False) as archive:
        key=sdp['key']
        A,F,S,Z=(archive[f'{key}_{item}'] for item in ('primal_A','voluntary_F','honest','dual_Z'))
        lower=dual_lower(deposit.Q,S,F,.95,float(sdp['dual_y']),Z)
        upper=max(extreme(deposit.Q.padded.embed(x)-f)[0] for x in A for f in F)
    discrepancies['archived_sdp_dual']=abs(lower-float(sdp['epsilon_lower']))
    discrepancies['archived_sdp_primal']=abs(upper-float(sdp['epsilon_upper']))
    knots=np.unique(np.r_[np.linspace(0.,.575,121),np.geomspace(.575e-6,.575,31)])
    continuous,_=certified_prefix(model.p,model.penc,'I',knots,1000,.01,model.checks)
    reference=json.loads((source/'experiment_012_metadata.json').read_text(encoding='utf-8'))
    lock=next(r['continuous_lock'] for r in reference['reference'] if r['dynamics']=='SYK' and r['candidate']=='D')
    discrepancies['continuous_passive_lock']=abs(continuous-lock)
    if max(discrepancies.values())>1e-8:
        raise RuntimeError(f'Experiment 012 reproduction failed: {discrepancies}')
    values={**observed,'archived_SDP_lower':lower,'archived_SDP_upper':upper,'continuous_passive_lock':continuous,
            'absolute_errors':discrepancies}
    (output/'experiment_013_audit.json').write_text(json.dumps(values,indent=2)+'\n',encoding='utf-8')
    (output/'experiment_013_experiment_012_clarification.md').write_text(clarification(values),encoding='utf-8')
    return values


def clarification(v):
    return fr"""# What the Experiment 012 bound of 0.8835 means

Experiment 012 considered independent 12-Majorana QET and 16-Majorana pad rails, with 1,000 composite preparations. Bob's energy-support even algebra and the restricted pad even algebra were available throughout. Alice could choose any deposited density operator, including an arbitrary state outside the honest span or a state entangled with a private reference. Protected custody stopped her acting on the deposited rails after commitment and fixed their subsequent evolution. She could still measure an external purification and choose her classical declaration. The bound below uses a much simpler attack, an honest product preparation for the opposite bit with the genuine outcome record.

For claimed bit \(b\) and a fixed public and announced transcript \(\mathbf m\), let \(E_{{b,\mathbf m}}=U(t_V)^\dagger\iota(A_{{b,\mathbf m}})U(t_V)\) be the acceptance effect pulled back from \(t_V=0.575\) to commitment. Any fixed feedback is included in \(A\), and \(\iota\) is the allowed fermionic embedding. Here \(A\) can be **any collective** effect of the product of the available even algebras, with arbitrary classical processing of the public swaps and genuine announced outcomes. Bob can use a measurement ancilla initialized independently of the deposit. He receives no quantum side information from Alice at opening. Honest completeness is at least 0.95 for each claim, averaged over the honest protocol randomness. Access to extra physical modes at opening or across-time interventions in this verification game would change the model.

The fixed forced effect \(F_b\) is also represented at commitment, by pulling back the \(t_F=4.475\) readout. On one composite trial, Bob measures the local QET and pad Helstrom projectors, takes their parity and corrects the public swap. Across 1,000 trials he takes a majority with fair ties. There is no rejection on admissible input and no new message on this branch. For one strategy, \(p_b\) is voluntary acceptance and \(q_b=\operatorname{{Tr}}(\rho F_b)\) is forced output \(b\) in an alternative execution from the same deposit. The nonnegative gap is \([p_b-q_b]_+\), and worst-case consistency maximizes over claims and admissible strategies for the chosen verifier. The two probabilities are counterfactual marginals, so their difference is not a measured joint event.

For an honestly prepared opposite secret that keeps the genuine record, the single-copy cq blocks have the form \(\sigma_m\otimes \tau_{{b\oplus d\oplus m}}\). The QET block is common and has its actual Born weight. Classical labels include the public random swap, and the public mask is fixed in the comparison. The trace-norm tensor identity and multiplicativity of root fidelity reduce the cq comparison to the pad reductions. For 1,000 independent honest instances the upper bound on distance is the minimum of the telescoping bound and the product-fidelity bound. It is **{v['accessible_CQ_D_upper']:.14f}** at \(t_V\). Helstrom's inequality then gives \(p_b\ge0.95-D^{{\rm upper}}_{{1000}}={v['crossed_accept_lower']:.14f}\) for this crossed strategy. The reference majority decoder is correct with probability {v['forced_correct_honest']:.14f}, averaged over independent public swaps, so \(q_b={1-v['forced_correct_honest']:.14f}\).

The resulting worst-case lower bound, valid **for every verifier in the stated class** with the required completeness, is **{v['consistency_epsilon_lower']:.15f}**. The companion binding lower bound is {v['binding_violation_lower']:.15f}. The distance and gap inequalities are certificates for the stated states and access, evaluated numerically. The opposite-bit preparation is an achievable strategy. The bound neither assumes independence of arbitrary attackers nor extrapolates a one-copy consistency SDP. It does not determine the exact optimum among all collective verifiers or upper-bound the success of other attacks.

As a separate check, the archived one-copy QET-only SDP certificate was reconstructed from its saved primal, dual, conditional states and forced blocks. The resulting interval is [{v['archived_SDP_lower']:.10f}, {v['archived_SDP_upper']:.10f}]. That interval is for a different budget and verifier algebra. All reproduced values agree with the archive to within {max(v['absolute_errors'].values()):.3g} absolute error against the original \(10^{{-8}}\) validation tolerance.

The separate passive continuous certificate was reproduced through \(Jt/\hbar={v['continuous_passive_lock']:.10f}\). It uses the pad distance with the QET outcome granted as a relaxation. The total cq bound at \(0.575\) is a pointwise result.

[Fidelity and trace-distance inequalities](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=169)
"""


if __name__=='__main__':
    print(audit(PhysicalModel('SYK',{}),ROOT/'results')['consistency_epsilon_lower'])
