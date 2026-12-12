"""Scientific report from the audited consistency games."""


def fmt(value,digits=6):
    return '—' if value is None else f'{value:.{digits}g}'


CHOICE={'A':'quantum','B':'tag','C':'joint','D':'qet'}


def report(output,metadata,data):
    reproduction={x['dynamics']:x for x in data['reproduction']}
    syk=reproduction['SYK'];quad=reproduction['quadratic']
    baseline=next(x for x in data['hiding'] if x['dynamics']=='SYK' and x['candidate']=='D' and x['copies']==1000 and x['clock']==0)
    checks=metadata['validation']
    tabs={}
    for c in CHOICE:
        x=[r for r in data['adversarial'] if r['candidate']==c and r['dynamics']=='SYK' and r['copies']==1000
           and r['fit']=='family' and r['verifier']==CHOICE[c]]
        tabs[c]=(max(x,key=lambda r:r['binding_violation']),max(x,key=lambda r:r['inconsistency_gap']))
    def sample(c,kind='SYK'):
        return next(x for x in data['hiding'] if x['candidate']==c and x['dynamics']==kind and
                    x['copies']==1000 and x['clock']==0.)
    def tests(c,method,fit='pairwise',hypothesis='switched_pad'):
        return [r for r in data['verification'] if r['candidate']==c and r['dynamics']=='SYK' and r['clock']==.575
                and r['verifier']==method and r['fit']==fit and r['hypothesis']==hypothesis]
    pairA=tests('A','quantum')[0]['false_accept']
    energyA=tests('A','qet')[0]['false_accept']
    zeroA=tests('A','zero')[0]['false_accept']
    pulseA=tests('A','pulse')[0]['false_accept']
    covA=tests('A','covariance')[0]['false_accept']
    familyA=max(r['primal_worst_family'] for r in tests('A','quantum','family'))
    A_late=max((r for r in data['adversarial'] if r['candidate']=='A' and r['dynamics']=='SYK' and
                r['policy']=='late_encode' and r['copies']==1000 and r['verifier']=='quantum' and r['fit']=='family'),
               key=lambda row:row['binding_violation'])
    B=max((r for r in data['adversarial'] if r['candidate']=='B' and r['dynamics']=='SYK' and r['verifier']=='tag'
           and r['policy']=='uncorrelated_registers' and r['copies']==1000),key=lambda row:row['inconsistency_gap'])
    external=next(x for x in data['trusted_external'] if x['dynamics']=='SYK' and x['architecture']=='pedersen' and
                  x['policy']=='inconsistent_physical_input')
    cert=next(x for x in data['trusted_external'] if x['dynamics']=='SYK' and x['architecture']=='trusted_custody' and x['policy']=='honest')
    active=max(r['P_guess_lower'] for r in data['active'] if r['candidate']=='D' and r['clock']==.575)
    lines=[
        '# Experiment 011 — Binding voluntary opening to autonomous escrow',
        '',
        '**The modeled trusted custody control passed the consistency checks for the sampled lock and fixed decoding window.** The untrusted tests exposed a way to substitute or delay a pad, a readable tag that leaked the pad, or a commitment to a pad different from the one physically stored. The trust control models an apparatus that prepares and protects the actual escrow input.',
        '',
        '## Reference reproduction and protocol',
        '',
        '| Dynamics | Composite preparations | Sampled lock end | Fixed decoding window | Minimum late accuracy |',
        '|---|---:|---:|---|---:|',
    ]
    for r in data['reproduction']:
        interval='—' if not r['feasible'] else f"{fmt(r['T_unlock'])}–{fmt(r['T_end'])}"
        lines.append(f"| {r['dynamics']} | 1,000 | {fmt(r['T_lock'])} | {interval} | {fmt(r['late_minimum'])} |")
    lines.extend([
        '',
        f'At the SYK lock endpoint the sampled passive upper bound is {0.5+syk["early_max_advantage"]:.7f} and the largest tested active guess is {active:.7f}. The original one-shot pad substitution violation is {syk["previous_pad_substitution_violation"]:.6g}. The archived delayed-measurement violation of {syk["previous_delayed_binding_violation"]:.7f} is reproduced by replaying the Experiment 010 policies. The replay checks the original fixed decoder and full energy-meter access from preparation.',
        '',
        '**Commit(s).** Alice records an escrow pad r, publishes c = s XOR r, and prepares the candidate quantum state. For independent copies she publishes independent uniform swap bits dᵢ, and the physical pad on each copy is r XOR dᵢ. This reproduces the fresh masks of Experiment 010 because its public mask on copy i is c XOR dᵢ. In the independent construction, Alice locally projects the 12-Majorana QET system with q0123 and records mᵢ. She prepares the separate 16-Majorana release register in the state that encodes r XOR dᵢ XOR mᵢ. Alice’s outcome record is initially private. The mask and swap bits are public. The external architecture additionally publishes C.',
        '',
        '**VoluntaryOpen(r, m) and Verify(r, m).** Alice reveals the pad and a QET outcome for each copy. Bob uses dᵢ to determine the pad hypothesis for that copy and tests the accessible energy or conditional quantum record. He outputs c XOR r only on acceptance. Early and late measurements use the same access. Bob has the full support of the QET energy meter, including its left modes, plus the restricted-right algebra of the pad register when that register is present. The 1,000-copy test freezes the rule on counts of successful binary effects at 95% honest acceptance. Abort makes the entire attempted opening unsuccessful.',
        '',
        '**ForcedOpen(t).** With no additional message from Alice, Bob uses a fixed measurement calibrated from both known hypotheses, corrects the prescribed swap on each copy, takes a majority with fair ties and outputs c XOR the decoded r. On admitted states this implementation has binary outputs and q_fail = 0. An unreliable output from an invalid input is a denial-of-service risk even when no rejection outcome is emitted. The trusted control can reject admission, recorded as q_fail = 1. These are separate events.',
        '',
        'Alice controls her local input operations, private ancillas and announcement policy in the untrusted runs. The test family includes access to retained Alice modes at the documented intervention times. The energy and pad meters are always in Bob’s access. The nominal forced trajectories use fixed Hamiltonians. Only the explicitly trusted control assumes an apparatus prevents Alice from changing the prepared escrow after admission and issues a private authenticated record of the actual pad upon voluntary opening. The apparatus does not reveal the pad or a pad-dependent public label early.',
        '',
        'Each preparation count refers to copies of the entire architecture. A uses one 12-Majorana register per copy. C and D use two registers per copy, 12 and 16 Majoranas. B additionally uses a four-Majorana even-parity tag. Trusted custody adds a private record and Pedersen adds one public group element for the logical pad. The numerical 1,000-copy target therefore means 2,000 rail-register preparations in C and D, plus the stated resources in B or the certified controls.',
        '',
        '## 1. Is independent-register substitution structural?',
        '',
        'For an honest copy of physical pad a = r XOR d, the joint opening record in outcome block m is σₘ ⊗ ρ[a XOR m], with a subnormalized QET state σₘ and normalized pad state ρ. Tracing out the pad gives σₘ exactly. Keeping m and the public mask fixed, any QET-only verifier for a given declaration therefore accepts with the same probability when that declaration matches the stored pad and when it is substituted. A rule that depends on the declaration can favor one value, without learning whether it matches the escrow. The equality holds at any energy resolution and copy count. Malicious correlations can change the QET marginal, but the marginal alone does not certify which pad was stored. The saved records give all outcome bins for the crossed comparison.',
        '',
        '## 2–3. Do joint states or QET authenticate the stored value?',
        '',
        '| Candidate | Tested mechanism | Limit found |',
        '|---|---|---|',
        '| A | On the same register apply b02 to encode physical pad 1, then project b01 | Its conditional state links a genuine outcome to the physical operation, but that operation can be deferred. |',
        '| B | Append an orthogonal even-parity tag using four Majoranas | Bob reads the tag at preparation. A dishonest source can prepare the tag and the escrow inconsistently. |',
        '| C | Use the product of a QET spectral sign and an accessible pad sign | It adds some pad information to the audit, subject to the same concealment tradeoff in the early interval. |',
        '| D | Energy audit on the independent QET register | Exact blindness to changing the declared pad at fixed outcome. |',
        '',
        f'At time 0.575 for A and declared physical pad 0, the one-shot switched-pad false acceptance is {energyA:.9g} with the calibrated QET energy readout, {zeroA:.9g} with zero rotation, {pulseA:.9g} with an explicit π/8 feedback pulse, and {covA:.9g} with the covariance readout. The optimal accessible POVM reaches {pairA:.6g}. The calibrated feedback matches the zero-angle result within numerical tolerance, and the explicit pulse provides a small pairwise improvement without fixing delayed choice. The large POVM improvement comes from access to the conditional state. The experiment found no QET advantage for binding the stored pad.',
        '',
        '## 4–5. What happens with coherent storage, fabrication, and inconsistent preparation?',
        '',
        'The challenge forks the same committed strategy S, including its public mask and swaps, into voluntary and forced experiments. For a chosen attempted secret b, the verifier checks the opening in the first branch. In the alternative branch it applies the fixed autonomous measurement without that opening. We report p₀ + p₁ − 1 clipped at zero as the tested voluntary binding violation. The randomized challenge scores one half of p_b + q_(1-b) + q_fail. The inconsistency gap max_b(0, p_b − q_b) records excess voluntary success over the corresponding forced outcome. A separate witness max_b(0, p_b + q_(1-b) − 1) excludes failure. These are computed from alternative-branch marginals. They do not claim simultaneous joint outcomes.',
        '',
        '| Candidate | Voluntary verifier | Highest tested binding violation | Highest inconsistency gap | Strategy witnessing inconsistency |',
        '|---|---|---:|---:|---|',
    ])
    for name,(binding,gap) in tabs.items():
        lines.append(f"| {name} | {CHOICE[name]} | {fmt(binding['binding_violation'])} | {fmt(gap['inconsistency_gap'])} | {gap['policy'].replace('_',' ')} at {fmt(gap['clock'])} |")
    lines.extend([
        '',
        f'The A late-encoding strategy reaches p₀ = {fmt(A_late["p0"])} and p₁ = {fmt(A_late["p1"])} at clock {fmt(A_late["clock"])}. It starts from the same unmeasured register and chooses the local encoding after commitment. An explicit coherent alternative reverses the retained projective flag and chooses the encoding before measuring again. The other attacks include fabricated outcome labels, genuine late measurement, coherent flag reversal, retained pad-flag steering, a local post-commitment flip, selective abort and intentionally invalid preparation. The two-copy state test propagates its off-diagonal terms explicitly. Reduced density-operator optimization takes the maximum eigenvalue of the sum of the two compressed effects on the actual prepared span, with a fixed genuine outcome. This calculation makes no completeness claim about optimal attacks on the full system.',
        '',
        f'The one-shot quantum Neyman–Pearson SDP has a primal effect and a dual certificate for the switched-pad pair. For a sampled family, the solution evaluates pairwise and mixture effects as achievable worst-case upper bounds and uses individual and mixture dual values as lower bounds. Classical minimax verification solves the joint linear program over those alternatives. At 0.575 the quantum family result for A has worst false acceptance up to {familyA:.6g} across declarations for the calibrated family. The final 1,000-copy binding comparisons use the declared fixed count rule. They do not extrapolate a one-shot SDP to a collective 1,000-copy optimum.',
        '',
        f'A fabricated readable tag in B gives p₀={fmt(B["p0"])} and q₁={fmt(B["q1"])} at the same public mask. The tag can stop equivocation within its own record while leaving the physical escrow inconsistent.',
        '',
        '## 6. What happens to early hiding?',
        '',
        '| Candidate | Passive upper at preparation | Sampled lock | Continuous passive certificate | Fixed decode begins if lock criterion passes | Lock ratio |',
        '|---|---:|---:|---:|---:|---:|',
    ])
    for c in CHOICE:
        x=sample(c)
        lines.append(f"| {c} | {fmt(x['passive_P_guess_upper'])} | {fmt(x['passive_sampled_lock'])} | "
                     f"{fmt(x['passive_certified_lock_M1000'])} | {fmt(x['earliest_fixed_window'])} | {fmt(x['R_lock'])} |")
    lines.extend([
        '',
        'The guessing probabilities here compare the two secrets given the public mask and swaps. Guessing Alice’s random outcome m from the QET register is a separate measurement task. The visibility of Bob’s tag in B reveals r with certainty even when Alice sends no opening. For C and D, granting Bob the hidden QET outcome for free gives a valid conservative pad-only fidelity bound. The continuous certificates reuse the Taylor, Lipschitz and spectral-floor bounds of Experiment 009 for the actual pad algebra and the same copy count. A is evaluated on the nonselective QET state with the outcome withheld. Active probes are explicit achievable guesses. A passive certificate has no active-adversary guarantee. The trusted or external record adds no passive leakage in the modeled honest preparation because the former stays private and the Pedersen commitment has the same distribution for both pads.',
        '',
        '## 7–8. What do trusted certification and a classical commitment supply?',
        '',
        f'The trusted control authorizes pad 0 and rejects pad 1 on the admitted honest state. It gives p₀={fmt(cert["p0"])}, p₁={fmt(cert["p1"])} and q₀={fmt(cert["q0"])} at the prescribed forced clock. An attempted mismatch is refused at admission. This positive control depends on ideal trusted preparation, private authenticated certification, and custody that keeps Alice from modifying the physical input. Binding in this case comes from the certification gate and works with the QET operation disabled.',
        '',
        f'The external control implements C = gʳhᵘ in the RFC 3526 group-14 prime-order subgroup, with uniform random u and a domain-separated hash-derived h. Uniform u makes the distribution independent of r. Computational binding requires hardness of discrete logarithms in the group and an unknown relation between the generators. This is a classical discrete-logarithm control with no post-quantum binding claim. In the mismatch test Alice successfully opens a valid commitment to pad 0 while the physical decoder produces pad 1 with probability {external["q1"]:.6g}. Voluntary acceptance is {external["p0"]:.6g} and the forced-opposite witness is {external["forced_opposite_witness"]:.6g}. [RFC 3526](https://www.rfc-editor.org/rfc/rfc3526.html#section-3) · [Pedersen commitment lecture notes](https://ocw.mit.edu/courses/6-857-network-and-computer-security-spring-2014/a4e7edfab813e07e0ef8ad48560b41f3_MIT6_857S14_Lec13.pdf#page=3)',
        '',
        'The forced decoder recovers a pad without receiving u and does not authenticate the Pedersen commitment. A proof of correct physical encoding would have to bind the actual input and custody to the committed value. A separate classical proof of knowledge of the opening randomness alone does not impose that relation. No simulated gate is presented as an implemented cryptographic security guarantee.',
        '',
        '## 9–10. What changes under quadratic dynamics, and when is escrow consistent?',
        '',
        '| Independent encoding dynamics | Leading accessible order | First sampled lock | Decoding window |',
        '|---|---:|---:|---|',
    ])
    for name in ('SYK','quadratic','decoupled'):
        x=next(r for r in data['protocols'] if r['candidate']=='D' and r['dynamics']==name)
        r=reproduction[name]
        interval='—' if not r['feasible'] else f"{fmt(r['T_unlock'])}–{fmt(r['T_end'])}"
        lines.append(f"| {name} | {fmt(x['leading_leakage_order'])} | {fmt(r['T_lock'])} | {interval} |")
    lines.extend([
        '',
        'Controls retain the encoded inputs, Majorana dimensions, Bob access and fixed copy budget. In the quadratic case the original energy meter remains an accessible comparison observable. It is not reinterpreted as the new Hamiltonian’s local work meter. The quadratic release takes longer to decode, with a longer hidden interval. The independent pad has no forced decoding window in the decoupled control. A uses left Majoranas within the energy-meter support, so its decoupled result can still release information by within-left dynamics. That provides a separate control on the role of scrambling. Certification works by the same private relation in both releasing Hamiltonians.',
        '',
        'The trusted control admits the designated input and supplies a private record that binds both opening paths to one pad. For the SYK case, the 0.51 passive threshold is certified continuously through 0.565417 and holds at sampled times through 0.575. The fixed decoder stays above 0.95 at the sampled points of the stated forced window. The comparison shows which guarantees the tested architectures need from preparation and custody, without establishing that a trusted party is necessary for all possible protocols. Knowledge of the Hamiltonian alone gives a simulator no copy of the unknown physical input.',
        '',
        '## Reproduction',
        '',
        f'Run `python -m experiments.experiment_011_escrow_consistency`. Use `python -m unittest discover -v` for the full suite. Maximum validated residual is {max(checks.values()):.3g}. The JSON names all tables and records the run parameters. The externally visible Pedersen group elements change between executions because commitment randomness is fresh.',
    ])
    (output/'experiment_011_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
