#!/usr/bin/env python3

import os, sys
# add MP-SPDZ dir to path so we can import from Compiler
sys.path.insert(0, os.path.dirname(sys.argv[0]) + '/../..')

from Compiler.library import listen_for_clients, accept_client_connection, public_input, start_timer, stop_timer
from Compiler.compilerLib import Compiler

from lrss import get_source_length
from share_io import read_blocks, write_shares_to_socket
from robust_lrss import get_mac_repetitions, mac_pairs, mac_peers, robust_lr_rec, robust_lr_share

usage = "usage: %prog [options] [args]"
compiler = Compiler(usage=usage)
compiler.parser.add_option("--threshold", dest="t")
compiler.parser.add_option("--num-parties", dest="n")
compiler.parser.add_option("--mu", dest="mu")
compiler.parser.add_option("--secpar", dest="secpar")
compiler.parser.add_option("--size", dest="size") # parallelization parameter
compiler.parser.add_option(
    "--reveal-masked-mac-diffs", action="store_true", default=False,
    help="Open freshly masked MAC differences and count peer approvals publicly",
)
compiler.parse_args()
if not compiler.options.t:
    compiler.parser.error("--threshold required")
if not compiler.options.n:
    compiler.parser.error("--num-parties required")
if not compiler.options.mu:
    compiler.parser.error("--mu required")
if not compiler.options.secpar:
    compiler.parser.error("--secpar required")
if not compiler.options.size:
    compiler.parser.error("--size required")

@compiler.register_function('robust_lrpss')
def robust_lrpss():
    '''
    Refresh robust LRSS shares by reconstructing and resharing.
    Assumes 128-bit field. 
    '''
    opt = compiler.options
    args = ("t", "n", "mu", "secpar", "size")
    t, n, mu, secpar, size = tuple(map(lambda x : int(getattr(opt, x)), args))
    if min(t, n, secpar, size) <= 0 or mu < 0:
        raise ValueError(
            "threshold, num-parties, secpar, and size must be positive; "
            "mu must be non-negative"
        )
    if t >= n:
        raise ValueError("threshold must be less than num-parties")

    PORT_BASE = public_input()
    listen_for_clients(PORT_BASE)
    socket = accept_client_connection(PORT_BASE)

    source_length = get_source_length(n, mu, secpar)

    start_timer(11)
    old_shares = []
    base_share_length = 2 * source_length + n + 1
    c = get_mac_repetitions(t, base_share_length, mu, secpar)
    pairs = mac_pairs(mac_peers(n))
    peer_count = n - 1
    keys_per_share = peer_count * c
    key_length = base_share_length + 1
    keys_end = base_share_length + keys_per_share * key_length
    tags_end = keys_end + keys_per_share
    new_key_blocks = [0] * (2 * len(pairs) * c)
    new_keys_end = tags_end + len(new_key_blocks)
    output_length = base_share_length + 3 * keys_per_share
    output_masks = []
    for i in range(n):
        blocks = read_blocks(i, new_keys_end + output_length, size)
        lrss_blocks = blocks[:base_share_length]
        mac_key_blocks = blocks[base_share_length:keys_end]
        tag_blocks = blocks[keys_end:tags_end]
        # Field addition is XOR. One independent honest contribution makes the
        # sum uniform, with every summand kept secret inside MPC.
        new_key_blocks = [total + value for total, value in zip(new_key_blocks, blocks[tags_end:new_keys_end])]
        output_masks.append(blocks[new_keys_end:])
        old_shares.append(
            (
                (
                    lrss_blocks[:source_length],
                    lrss_blocks[source_length],
                    lrss_blocks[source_length + 1:2 * source_length + 1],
                    lrss_blocks[2 * source_length + 1:],
                ),
                [
                    [tuple(mac_key_blocks[j:j + key_length])
                     for j in range(slot * c * key_length, (slot + 1) * c * key_length, key_length)]
                    for slot in range(peer_count)
                ],
                [tag_blocks[slot * c:(slot + 1) * c] for slot in range(peer_count)],
            )
        )
    stop_timer(11)
    start_timer(12)
    secret = robust_lr_rec(
        old_shares, size=size, expanded_keys=True,
        reveal_masked_mac_diffs=opt.reveal_masked_mac_diffs,
    )
    stop_timer(12)
    start_timer(13)
    key_blocks = iter(new_key_blocks)
    new_keys = {pair: [(next(key_blocks), next(key_blocks)) for _ in range(c)]
                for pair in pairs}
    new_shares = robust_lr_share(secret, t, n, mu, secpar, size=size, mac_keys=new_keys)
    stop_timer(13)

    start_timer(14)
    write_shares_to_socket(socket, new_shares, output_masks=output_masks)
    stop_timer(14)

if __name__ == "__main__":
    compiler.compile_func()
