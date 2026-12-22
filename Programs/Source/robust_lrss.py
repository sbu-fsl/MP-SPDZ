#!/usr/bin/env python3

import os
from math import ceil, log2
import sys
# add MP-SPDZ dir to path so we can import from Compiler
sys.path.insert(0, os.path.dirname(sys.argv[0]) + '/../..') 
from Compiler.library import print_ln, if_e, else_, start_timer, stop_timer
from Compiler.types import sgf2n, cgf2n, MemValue, MPCThread
from Compiler.compilerLib import Compiler # only used for testing

# we assume these modules reside in Programs/Source/
from lrss import lr_share
from utils import get_random_sgf2n_pair, mac, mac_expanded, obliv_interpolation_weights


def get_mac_repetitions(threshold, message_length, mu, secpar):
    """Minimal concatenation count for the 128-bit polynomial MAC.

    impl.tex (leakage-resilient MAC compiler) bounds failure by
    t(t+1) * 2**mu * (ell / 2**128)**c. secpar targets both robustness
    and LRSS statistical security; ell is the flattened LRSS share length.
    """
    denominator = 128 - log2(message_length)
    return max(1, ceil((secpar + log2(threshold * (threshold + 1)) + mu)
                       / denominator))


def mac_peers(num_parties):
    """List the other parties for each party, in ascending ID order."""
    return [[peer for peer in range(num_parties) if peer != party]
            for party in range(num_parties)]


def mac_pairs(peers):
    """List directed (verifier, owner) pairs in refresh input order."""
    return [(verifier, owner) for verifier, owners in enumerate(peers)
            for owner in owners]


def _parse_mac_message(share):
    source, ciphertext, seed_share, mask_share = share
    return [*source, ciphertext, *seed_share, *mask_share]

def robust_lr_share(
        msg: sgf2n,
        threshold: int,
        num_parties: int,
        mu: int, 
        secpar: int=40, 
        size: int=1,
        *,
        mac_keys: dict[tuple[int, int], list[tuple[sgf2n, sgf2n]]] | None = None,
) -> list[tuple]:
    '''
    Robust variant of lr_share obtained with pairwise MAC trick of Rabin and Ben-Or.

    Party i receives (lr_shares[i], verification_keys, authentication_tags).
    Keys are ordered by owner ID and tags by verifier ID, skipping i in both.
    Each key entry contains c independent pairs and each tag entry c components,
    even when c == 1. secpar targets both statistical security and robustness.
    Refresh can supply fresh secret MAC keys indexed by (verifier, owner).
    '''
    start_timer(131)
    n = num_parties
    lr_shares = lr_share(msg, threshold, n, mu, secpar, size)
    c = get_mac_repetitions(threshold, len(_parse_mac_message(lr_shares[0])), mu, secpar)
    stop_timer(131)
    # Key generation and authentication run together, one tape per owner.
    start_timer(134)
    peers = mac_peers(n)
    pairs = mac_pairs(peers)
    mac_messages = [[MemValue(x) for x in _parse_mac_message(share)]
                    for share in lr_shares]
    # keys[verifier, owner] authenticates the owner's share to the verifier.
    if mac_keys is None:
        keys = {
            pair: [(MemValue(sgf2n(0, size=size)), MemValue(sgf2n(0, size=size)))
                   for _ in range(c)]
            for pair in pairs
        }
    else:
        keys = {pair: [tuple(MemValue(value) for value in key) for key in mac_keys[pair]]
                for pair in pairs}
    tags = {pair: [MemValue(sgf2n(0, size=size)) for _ in range(c)] for pair in pairs}

    def authenticate_owner(owner):
        message = [x.read() for x in mac_messages[owner]]
        for verifier in peers[owner]:
            for repetition in range(c):
                slots = keys[verifier, owner][repetition]
                if mac_keys is None:
                    key = get_random_sgf2n_pair(size=size)
                    for slot, value in zip(slots, key):
                        slot.write(value)
                else:
                    key = tuple(slot.read() for slot in slots)
                tags[verifier, owner][repetition].write(mac(key, message))

    # Workers read shared messages and write disjoint owner columns.
    threads = [MPCThread(authenticate_owner, 'authenticate_owner', args=[owner],
                         single_thread=True) for owner in range(n)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    keys = {pair: [tuple(k.read() for k in key) for key in keys[pair]] for pair in pairs}
    tags = {pair: [tag.read() for tag in tags[pair]] for pair in pairs}
    stop_timer(134)
    return [
        (
            lr_shares[party],
            [keys[party, owner] for owner in peers[party]],
            [tags[verifier, party] for verifier in peers[party]],
        )
        for party in range(n)
    ]


def _private_quorum(approvals, quorum):
    """Test a quorum of secret approval bits in each SIMD lane."""
    # at_least[k] tracks whether at least k verifiers accepted so far.
    at_least = [1] + [0] * quorum
    for accepted in approvals:
        at_least = [1] + [accepted.if_else(previous, current)
                          for previous, current in zip(at_least, at_least[1:])]
    return at_least[quorum]


def robust_lr_rec(
        shares: list[tuple],
        size: int=1,
        *,
        expanded_keys: bool = False,
        reveal_masked_mac_diffs: bool = False,
) -> sgf2n:
    '''
    Reconstruct from at least two robust shares in original party order.

    Include one share per party, using the layout returned by robust_lr_share.
    With expanded_keys=True, keys contain a followed by ell coefficients,
    which are used directly in the MAC dot product.
    An owner needs acceptance from at least floor(n/2) other parties.

    By default MAC matches and owner validity bits stay secret through
    interpolation. Revealing masked differences makes both public.
    '''

    # Validate before creating tapes; zip must never hide missing components.
    n = len(shares)
    if n < 2:
        raise ValueError("at least two robust shares are required")
    message_length = len(_parse_mac_message(shares[0][0]))
    key_length = message_length + 1 if expanded_keys else 2
    compute_mac = mac_expanded if expanded_keys else mac
    c = None
    for _, owner_keys, verifier_tags in shares:
        if len(owner_keys) != n - 1 or len(verifier_tags) != n - 1:
            raise ValueError("each share requires n - 1 key lists and n - 1 tag lists")
        for keys_for_owner, tags_for_verifier in zip(owner_keys, verifier_tags):
            if c is None:
                c = len(keys_for_owner)
            if not c or len(keys_for_owner) != c or len(tags_for_verifier) != c:
                raise ValueError("all key/tag lists require the same positive repetition count")
            if any(len(key) != key_length for key in keys_for_owner):
                raise ValueError(f"each MAC key must have {key_length} blocks")

    start_timer(121)
    lr_shares = [s[0] for s in shares]
    peers = mac_peers(n)
    # MemValue shares scalar or SIMD values between MP-SPDZ threads.
    keys = {}
    tags = {}
    for party, (_, owner_keys, verifier_tags) in enumerate(shares):
        for peer, key_group, tag_group in zip(peers[party], owner_keys, verifier_tags):
            keys[party, peer] = [tuple(MemValue(k) for k in key) for key in key_group]
            tags[peer, party] = [MemValue(tag) for tag in tag_group]
    coords = [cgf2n(j, size=size) for j in range(1, n + 1)]
    mac_messages = [[MemValue(x) for x in _parse_mac_message(share)] for share in lr_shares]
    stop_timer(121)

    start_timer(122)
    # With an honest majority, an honest owner has at least this many honest
    # peers; a corrupt owner has fewer than this many corrupt peers.
    quorum = n // 2
    validity_type = cgf2n if reveal_masked_mac_diffs else sgf2n
    valid_coords = [MemValue(validity_type(0, size=size)) for _ in range(n)]

    def is_valid_coord(owner):
        message = [x.read() for x in mac_messages[owner]]
        approvals = []
        for verifier in peers[owner]:
            accepted = 1
            for repetition in range(c):
                key = tuple(k.read() for k in keys[verifier, owner][repetition])
                tag = tags[verifier, owner][repetition].read()
                expected = compute_mac(key, message)
                if reveal_masked_mac_diffs:
                    # A fresh nonzero mask per component and lane preserves zero exactly.
                    mask, _ = sgf2n.get_random_inverse(size=size)
                    matches = ((expected - tag) * mask).reveal() == 0
                else:
                    matches = tag.equal(expected)
                accepted = accepted * matches
            approvals.append(accepted)
        if reveal_masked_mac_diffs:
            # Public equality returns regint bits, so this sum counts approvals.
            valid = cgf2n(sum(approvals) >= quorum, size=size)
        else:
            valid = _private_quorum(approvals, quorum)
        valid_coords[owner].write(valid)

    # Each tape writes its owner's validity bit.
    threads = [MPCThread(is_valid_coord, 'is_valid_coord', args=[owner], single_thread=True)
               for owner in range(n)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    valid_coords = [bit.read() for bit in valid_coords]
    stop_timer(122)

    start_timer(123)
    # reconstruct from lr_shares using only shares projected onto valid_coords
    weights = obliv_interpolation_weights(coords, valid_coords, size=size)
    sources, ct, seed_shares, mask_shares_transposed = zip(*lr_shares)
    mixed_dot = lambda x, y : sum(xi * yi for xi, yi in zip(x,y))
    sdot = sgf2n.dot_product
    seed = [mixed_dot(column, weights) for column in zip(*seed_shares)]
    masks = [mixed_dot(column, weights) for column in zip(*mask_shares_transposed)]
    extractor_outputs = [sdot(seed, src) for src in sources]
    intermediate_shares = [ct[i] + extractor_outputs[i] + masks[i] for i in range(len(ct))]
    msg = mixed_dot(intermediate_shares, weights)
    stop_timer(123)
    return msg


if __name__ == "__main__":
    usage = "usage: %prog [options] [args]"
    compiler = Compiler(usage=usage)

    @compiler.register_function("test_robust_lrss")
    def test_robust_lrss():
        from Compiler.library import runtime_error_if

        def check_tags(shares, size):
            peers = mac_peers(len(shares))
            # Check every distinct verifier/owner pair and SIMD lane.
            for owner, (share, _, tags) in enumerate(shares):
                message = _parse_mac_message(share)
                for verifier, components in zip(peers[owner], tags, strict=True):
                    keys = shares[verifier][1][peers[verifier].index(owner)]
                    for key, tag in zip(keys, components, strict=True):
                        difference = (mac(key, message) - tag).reveal()
                        for lane in range(size):
                            runtime_error_if(difference[lane] != 0,
                                             'MAC key/tag layout mismatch')

        print_ln("ROBUST LRSS TESTS")

        print_ln("-----TEST 1: BASIC-----")
        msg = sgf2n(2)
        shares = robust_lr_share(
            msg=msg,
            threshold=1,
            num_parties=3,
            mu=1,
            secpar=40,
        )
        check_tags(shares, 1)
        rec_msg = robust_lr_rec(shares)
        error_pattern = (rec_msg - msg).reveal()
        @if_e(error_pattern != cgf2n(0))
        def _():
            print_ln("❌ TEST 1 FAILED\nreconstructed message=%s\nexpected message=%s", rec_msg.reveal(), msg.reveal())
        @else_
        def _():
            print_ln("✅ TEST 1 PASSED")

        print_ln("-----TEST 2: Vectorized-----")
        msg = sgf2n(list(range(100)))
        size = 100
        shares = robust_lr_share(
            msg=msg,
            threshold=1,
            num_parties=3,
            mu=1,
            secpar=40,
            size=size
        )
        check_tags(shares, size)
        rec_msg = robust_lr_rec(shares, size=size)
        error_pattern = (rec_msg - msg).reveal()
        @if_e(error_pattern != cgf2n(0))
        def _():
            print_ln("❌ TEST 2 FAILED\nreconstructed message=%s\nexpected message=%s", rec_msg.reveal(), msg.reveal())
        @else_
        def _():
            print_ln("✅ TEST 2 PASSED")

        print_ln("-----TEST 3: CORRUPTED SHARE AND TAGS-----")
        msg = sgf2n(42)
        shares = robust_lr_share(
            msg=msg,
            threshold=1,
            num_parties=3,
            mu=1,
            secpar=128,
        )
        lr_share_to_corrupt, keys, tags = shares[0]
        source, ciphertext, seed_shares, mask_shares = lr_share_to_corrupt
        shares[0] = (
            (source, ciphertext + sgf2n(1), seed_shares, mask_shares),
            keys,
            [[tag + sgf2n(1) for tag in components] for components in tags],
        )
        rec_msg = robust_lr_rec(shares)
        error_pattern = (rec_msg - msg).reveal()
        @if_e(error_pattern != cgf2n(0))
        def _():
            print_ln("❌ TEST 3 FAILED\nreconstructed message=%s\nexpected message=%s", rec_msg.reveal(), msg.reveal())
        @else_
        def _():
            print_ln("✅ TEST 3 PASSED")

        print_ln("-----TEST 4: EVEN PARTY COUNT, SIMD-----")
        size = 4
        msg = sgf2n([3, 5, 8, 13])
        shares = robust_lr_share(
            msg=msg,
            threshold=1,
            num_parties=4,
            mu=1,
            secpar=128,
            size=size,
        )
        check_tags(shares, size)
        rec_msg = robust_lr_rec(shares, size=size)
        error_pattern = (rec_msg - msg).reveal()
        @if_e(error_pattern != cgf2n(0))
        def _():
            print_ln("❌ TEST 4 FAILED\nreconstructed message=%s\nexpected message=%s", rec_msg.reveal(), msg.reveal())
        @else_
        def _():
            print_ln("✅ TEST 4 PASSED")

        print_ln("-----TEST 5: PEER QUORUM BOUNDARY, SIMD-----")
        # In each lane, reject a different corrupted owner with one peer's
        # acceptance. Every other owner has exactly two acceptances.
        peers = mac_peers(len(shares))
        for owner in range(4):
            share, keys, tags = shares[owner]
            source, ciphertext, seed_shares, mask_shares = share
            corrupted = [int(lane == owner) for lane in range(size)]
            share = (source, ciphertext + sgf2n(corrupted), seed_shares, mask_shares)
            message = _parse_mac_message(share)
            tags = []
            for peer_slot, verifier in enumerate(peers[owner]):
                owner_keys = shares[verifier][1][peers[verifier].index(owner)]
                mismatch = cgf2n([
                    int(peer_slot >= (1 if lane == owner else 2))
                    for lane in range(size)
                ])
                tags.append([
                    mac(key, message) + mismatch * cgf2n([
                        int(lane % len(owner_keys) == repetition)
                        for lane in range(size)
                    ])
                    for repetition, key in enumerate(owner_keys)
                ])
            shares[owner] = (share, keys, tags)
        for reveal in (False, True):
            rec_msg = robust_lr_rec(shares, size=size, reveal_masked_mac_diffs=reveal)
            error_pattern = (rec_msg - msg).reveal()
            for lane in range(size):
                runtime_error_if(error_pattern[lane] != 0,
                                 f'Peer quorum failed in lane {lane} (reveal={reveal})')
        print_ln("✅ TEST 5 PASSED")

        print_ln("-----TEST 7: SINGLE COMPONENT CORRUPTION, SCALAR-----")
        msg_scalar = sgf2n(42)
        scalar_shares = robust_lr_share(msg_scalar, 1, 3, 1, 128)
        peers = mac_peers(len(scalar_shares))
        c = len(scalar_shares[0][1][0])
        assert c > 1
        for repetition in (0, c - 1):
            corrupted_shares = list(scalar_shares)
            share, keys, _ = scalar_shares[0]
            source, ciphertext, seed, masks = share
            share = (source, ciphertext + sgf2n(1), seed, masks)
            message = _parse_mac_message(share)
            tags = [
                [mac(key, message) + int(r == repetition)
                 for r, key in enumerate(scalar_shares[verifier][1][peers[verifier].index(0)])]
                for verifier in peers[0]
            ]
            corrupted_shares[0] = (share, keys, tags)
            for reveal in (False, True):
                result = robust_lr_rec(corrupted_shares, reveal_masked_mac_diffs=reveal)
                runtime_error_if((result - msg_scalar).reveal() != 0,
                                 f'Single component corruption was accepted (reveal={reveal})')
        print_ln("TEST 7 PASSED")

        print_ln("-----TEST 6: PUBLIC ZERO CHECK, UPPER FIELD BITS-----")
        # Zero comparison must inspect the upper half of a 128-bit field too.
        column = [cgf2n([0, 1 << 64, 1 << 127, 1]), cgf2n([0, 0, 0, 0])]
        frequency = sum(entry == 0 for entry in column)
        valid = cgf2n(frequency >= 2, size=4)
        @if_e(valid != cgf2n([1, 0, 0, 0]))
        def _():
            print_ln("❌ TEST 6 FAILED: validity=%s", valid)
        @else_
        def _():
            print_ln("✅ TEST 6 PASSED")
    
    compiler.compile_func()
