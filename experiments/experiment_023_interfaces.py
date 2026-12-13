"""Compare independent vectors with the archived decoder and protocol interfaces.

Only this module imports prior experiment code, within black-box replay functions.
"""
from hashlib import sha256
from itertools import combinations, product

import numpy as np

from experiments.experiment_023_reference import (
    archive_draws, block_reference, dephasing_grid, profile,
)


def replay_dephasing(data,check):
    """Re-execute only the unmodified channel routine as a comparison target."""
    from experiments.experiment_020_channels import dephasing
    for gamma in (.001,.005):
        times,dense,zero_start = dephasing_grid(gamma)
        target,residual = dephasing(profile(8)[1],times,gamma)
        ode = archive_draws('dephasing',gamma,8)[0][1][0]
        check('dephasing_ode_dense',abs(ode-dense[30]))
        check('dephasing_zero_start',max(abs(dense-zero_start)))
        for i,t in enumerate(times):
            data['dephasing_grid'].append(dict(rate=gamma,clock=t,mirror_fraction=.85+.005*i,
                dense=dense[i],zero_start=zero_start[i],DOP853_at_mirror=ode if i==30 else None,
                archived_routine_replay=target[i],replay_trace_check=residual,
                replay_minus_dense=target[i]-dense[i]))


def wire(bits):
    value = 0
    for x in bits:
        value = 2*value+int(x)
    size = (len(bits)+7)//8
    payload = (value<<(8*size-len(bits))).to_bytes(size,'big')
    return b'PST020\x01'+len(bits).to_bytes(8,'big')+payload


def digest(session,encoded,role='preimage',register=''):
    h = sha256(b'PST-ADMISSION-021\x01')
    for part in (role.encode(),session.encode(),register.encode(),encoded):
        h.update(len(part).to_bytes(4,'big'))
        h.update(part)
    return h.digest()


def masked_law(check):
    for S in combinations(range(4),2):
        hist = []
        for w in (0,1):
            outcomes = []
            for d in product((0,1),repeat=4):
                outcomes.append(tuple(di^w if j in S else di for j,di in enumerate(d)))
            hist.append(sorted(outcomes))
        check('masked_clear_messages',int(len(set(hist[0]))!=16 or hist[0]!=hist[1]))


def decoder_replay(data,check):
    from experiments.experiment_020_codes import choose_block, encode

    for row in data['coding']:
        k = row['width']
        words,lookup,_,_ = block_reference(k)
        trials = list(product((-1,0,1),repeat=row['n']))
        actual = choose_block(np.asarray(trials),'hamming4',k)
        row['decoder_mismatches'] = sum(int(lookup.get(obs,-1)!=idx) for obs,idx in zip(trials,actual,strict=True))
        row['encoder_mismatches'] = sum(int(tuple(encode(bits,'hamming4'))!=word)
            for bits,word in zip(product((0,1),repeat=k),words,strict=True))
        check('archived_decoder_exhaustive',row['decoder_mismatches']+row['encoder_mismatches'])


def protocol_checks(data,check):
    from experiments.experiment_022_protocol import SessionRegistry, PolicyError

    masked_law(check)
    decoder_replay(data,check)
    rng = np.random.default_rng(81023)
    bits = rng.integers(0,2,size=257,dtype=np.int8)
    w0 = wire(bits)
    w1 = wire([1-bits[0],*bits[1:]])
    def log(case,outcome,scope):
        data['interfaces'].append(dict(case=case,observation=outcome,scope=scope))
    def denied(fn):
        try:
            fn()
        except PolicyError:
            return True
        return False
    for variant in ('hash','ideal'):
        sid = f'audit-{variant}'
        reg = SessionRegistry(max_attempts=1)
        escrow,alice,router,bob = reg.setup(sid,variant=variant,code='hamming4')
        words = escrow.prepare(sid,alice,w0,rng)
        escrow.deposit(sid,alice,words)
        escrow.commit(sid,alice)
        transcript = escrow.public_record(sid)
        if variant=='hash':
            hits = [digest(sid,w)==transcript['commitment'] for w in (w0,w1)]
            check('known_pair_hash',int(hits!=[True,False]))
            log('public main hash','one of two known preimages matches, TV=1','before challenge')
        selected = escrow.challenge(sid,router,rng.integers)
        for i in escrow.identifiers:
            role = 'masked' if i in selected else 'mask'
            escrow.disclose(sid,alice,i,role)
            if i in selected:
                escrow.audit_source(sid,router,i)
        check('ideal_rechallenge',int(not denied(lambda:escrow.challenge(sid,router))))
        check('full_fixture_admission',int(not escrow.finalize(sid,router)))
        check('early_ideal_query',int(not denied(lambda:escrow.forced_result(sid,bob))))
        if variant=='hash':
            # Independent attack even when the main digest is removed from view.
            opens = dict(escrow.public_record(sid)['openings'])
            receipt = next(r for r in transcript['receipts'] if r.register not in selected)
            md = opens[receipt.register][1][15:]
            ys = [w[:15]+bytes(a^b for a,b in zip(md,w[15:],strict=True)) for w in (w0,w1)]
            hits = [digest(sid,y,'masked',receipt.register)==receipt.y_tag for y in ys]
            check('receipt_only_known_pair',int(hits!=[True,False]))
            log('one public retained masked-value receipt and its opened mask',
                'one of two known preimages matches, TV=1','main digest withheld from the test')
        escrow.start_clock(sid,router)
        check('forged_opening',int(escrow.voluntary_open(sid,alice,w1).preimage is not None))
        escrow.disconnect(sid,alice)
        escrow.advance_clock(sid,router,32*np.pi)
        output = escrow.forced_result(sid,bob)
        check('forced_without_alice',int(output.preimage!=w0))
        log(f'{variant} disconnect after admission',output.decision,'257-bit Hamming black-box execution')
        check('same_namespace_cap',int(not denied(lambda:reg.setup('second'))))
        another = SessionRegistry(max_attempts=1)
        another.setup(sid)
    log('session namespace','same identifier admitted by a different registry','outside one persistent supervisor')
    # No physical source reaches the comparator in this control. Retaining
    # the private expected preimage is insufficient for this particular API.
    for origin,erase in ((0.,True),(float(2**61),False)):
        sid = f'clock-{int(origin)}'
        escrow,alice,router,bob = SessionRegistry().setup(sid,channel=(0.,0.,1.) if erase else None)
        words = escrow.prepare(sid,alice,w0,rng)
        escrow.deposit(sid,alice,words)
        escrow.commit(sid,alice)
        chosen = escrow.challenge(sid,router,rng.integers)
        for i in escrow.identifiers:
            escrow.disclose(sid,alice,i,'masked' if i in chosen else 'mask')
            if i in chosen:
                escrow.audit_source(sid,router,i)
        escrow.finalize(sid,router)
        escrow.advance_clock(sid,router,origin)
        escrow.start_clock(sid,router)
        if erase:
            escrow.advance_clock(sid,router,32*np.pi)
            actual = escrow.forced_result(sid,bob).decision
            log('all retained outputs erased',actual,'ideal comparator has the correct private witness')
            check('no_escrow_fallback',int(actual!='failed'))
        else:
            escrow.advance_clock(sid,router,origin)
            reads = escrow.forced_result(sid,bob).preimage==w0
            log('large binary64 clock origin',f'origin=2^61, elapsed={escrow.elapsed}, released={reads}',
                'numerical scheduling counterexample in 022, outside exact real clock')
            check('clock_rounding_replay',int(not reads or escrow.elapsed!=0.))
    flags = []
    for bit,w in enumerate((w0,w1)):
        sid = 'public-timing'
        s,a,r,_ = SessionRegistry().setup(sid)
        words = s.prepare(sid,a,w,rng)
        s.deposit(sid,a,words)
        s.commit(sid,a)
        chosen = s.challenge(sid,r,rng.integers)
        for i in s.identifiers:
            s.disclose(sid,a,i,'masked' if i in chosen else 'mask')
            if i in chosen:
                s.audit_source(sid,r,i)
        s.finalize(sid,r)
        s.start_clock(sid,r)
        s.advance_clock(sid,r,1.)
        if bit:
            s.voluntary_open(sid,a,w)
        flags.append(s.public_record(sid)['voluntary_delivered'])
    check('timing_signal',int(flags!=[False,True]))
    log('secret-dependent voluntary delivery',f'flags={flags} at t=1, TV=1',
        'outside common side information, includes a voluntary disclosure in one world')
