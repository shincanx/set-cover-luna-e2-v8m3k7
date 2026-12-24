"""Exact minimum set cover for a batch of instances.

Method, in short:

* Every subset becomes a bit mask over the universe (at most 40 bits,
  so one Python integer).  Duplicate subsets and subsets dominated by
  another subset are dropped; neither can belong to a cover that a
  kept subset could not replace at the same size.  Elements are then
  relabelled by increasing degree, so the lowest set bit of an
  uncovered mask is always a rarest uncovered element and scanning
  the set bits visits elements in degree order.
* A fractional dual solution gives a lower bound.  Element weights
  are raised in passes: in pass t no weight may exceed
  t / sqrt(degree), and each weight rises as far as the slack of the
  subsets containing it allows.  This discretises the primal-dual
  raising process in which rare elements gain weight fastest, and
  the result is dual feasible: every subset holds at most one unit
  of weight.  In any partial cover the total weight of the
  still-uncovered elements therefore bounds from below the number
  of subsets still needed.  A counting bound and a packing bound
  (uncovered elements pairwise sharing no subset need distinct
  subsets) are used alongside it.
* A greedy cover and then a beam search give an upper bound.  The
  beam keeps the states (uncovered masks) of least uncovered dual
  weight after each number of subsets, expanding a state by the
  candidate subsets for its rarest uncovered element.  When the
  upper bound meets the lower bound the instance is settled.
* Otherwise branch and bound looks for a strictly smaller cover.
  Branching picks an uncovered element with the fewest allowed
  candidate subsets and uses exclusion branching: branch i takes
  the i-th candidate and forbids the earlier candidates, so the
  branches partition the space of covers and no memo table is
  needed.  One scan of the uncovered elements in degree order
  computes the packing bound and the branch element together.
  Nodes are also pruned by the dual weight bound, and subsets whose
  dual slack is too large to belong to a cover within the remaining
  budget are forbidden dynamically: a cover of r subsets containing
  a subset of slack s can cover at most r - s units of dual weight,
  so when the uncovered weight exceeds that, the subset is out.
  A single remaining candidate is forced, and a one-subset
  remainder is checked directly.

Input is one batch: T, then per instance "U M" and M lines "k" plus
k element indices.  The answer per instance is the fewest subsets
covering the universe, or -1 when some element is in no subset.
"""

import os
import sys
from bisect import bisect_left

SCALE = 4096
BITS = [1 << i for i in range(64)]
ALPHAS = (0.3, 0.6, 0.9, 1.3, 2.0)


def greedy_cover(masks, full):
    """Size of the greedy cover, largest gain first."""
    uncovered = full
    count = 0
    while uncovered:
        gains = [(m & uncovered).bit_count() for m in masks]
        best_gain = max(gains)
        if best_gain == 0:
            return 10 ** 9
        uncovered &= ~masks[gains.index(best_gain)]
        count += 1
    return count


def solve_one(universe, raw_masks):
    """Exact minimum cover size for one instance, or -1."""
    full = (1 << universe) - 1
    union = 0
    unique = set()
    for mask in raw_masks:
        if mask:
            unique.add(mask)
            union |= mask
    if union != full:
        return -1
    masks = sorted(unique, key=int.bit_count, reverse=True)
    if masks[0] == full:
        return 1
    sizes = [m.bit_count() for m in masks]
    if sizes[0] != sizes[-1]:
        kept = []
        kept_sizes = []
        for mask, size in zip(masks, sizes):
            dominated = False
            for other, other_size in zip(kept, kept_sizes):
                if other_size == size:
                    break
                if mask | other == other:
                    dominated = True
                    break
            if not dominated:
                kept.append(mask)
                kept_sizes.append(size)
        masks = kept
        sizes = kept_sizes
    total = len(masks)
    max_size = sizes[0]

    # Relabel elements by increasing degree; build candidate lists,
    # element lists and candidate bit masks in the same pass.
    degrees = [0] * universe
    for mask in masks:
        rest = mask
        while rest:
            low = rest & -rest
            degrees[low.bit_length() - 1] += 1
            rest ^= low
    order = sorted(range(universe), key=degrees.__getitem__)
    rank = [0] * universe
    for new, old in enumerate(order):
        rank[old] = new
    cand = [[] for _ in range(universe)]
    cand_mask = [0] * universe
    elems = []
    relabelled = []
    for index, mask in enumerate(masks):
        new_mask = 0
        members = []
        rest = mask
        while rest:
            low = rest & -rest
            element = rank[low.bit_length() - 1]
            new_mask |= BITS[element]
            members.append(element)
            cand[element].append(index)
            cand_mask[element] |= BITS[index]
            rest ^= low
        relabelled.append(new_mask)
        elems.append(members)
    masks = relabelled
    degrees = [degrees[old] for old in order]

    upper = greedy_cover(masks, full)
    lower = -(-universe // max_size)
    used = 0
    packing = 0
    for element in range(universe):
        bits = cand_mask[element]
        if not bits & used:
            packing += 1
            used |= bits
    if packing > lower:
        lower = packing
    if upper <= lower:
        return upper

    # Fractional dual weights by capped ascent passes.  An element
    # whose raise was limited by slack rather than by the cap has a
    # tight subset and can never rise again, so it leaves the active
    # list for the remaining passes.
    inv_sqrt = [d ** -0.5 for d in degrees]
    slack = [1.0] * total
    weight = [0.0] * universe
    active = list(range(universe))
    for alpha in ALPHAS:
        still_active = []
        for element in active:
            room = alpha * inv_sqrt[element] - weight[element]
            if room <= 1e-12:
                still_active.append(element)
                continue
            cand_e = cand[element]
            raise_by = min(map(slack.__getitem__, cand_e))
            if raise_by >= room:
                raise_by = room
                still_active.append(element)
            if raise_by > 1e-12:
                weight[element] += raise_by
                for s in cand_e:
                    slack[s] -= raise_by
        active = still_active
        if not active:
            break
    dual_total = sum(weight)
    dual_lower = int(dual_total + 0.999999)
    if dual_lower > lower:
        lower = dual_lower
    if upper <= lower:
        return upper

    # Byte tables of scaled dual weight over the uncovered mask.
    scaled = [0] * 40
    for element in range(universe):
        scaled[element] = int(weight[element] * SCALE)
    tables = []
    for chunk in range(5):
        table = [0]
        for wi in scaled[chunk * 8:chunk * 8 + 8]:
            table += [x + wi for x in table]
        tables.append(table)
    tab0, tab1, tab2, tab3, tab4 = tables

    # Beam search for a cover smaller than the greedy one, keeping
    # the states of least uncovered dual weight at each level.  The
    # first beam branches on the rarest uncovered element; when the
    # gap to the lower bound is still at least two, a second beam
    # branching on the commonest uncovered element explores a
    # different part of the cover space.
    def beam(width, cap, commonest):
        states = [full]
        for level in range(1, cap):
            nxt = set()
            add = nxt.add
            for uncovered in states:
                if commonest:
                    element = uncovered.bit_length() - 1
                else:
                    element = (uncovered & -uncovered).bit_length() - 1
                for s in cand[element]:
                    add(uncovered & ~masks[s])
            if 0 in nxt:
                return level
            room = cap - 1 - level
            scored = []
            for uncovered in nxt:
                wt = (tab0[uncovered & 255]
                      + tab1[(uncovered >> 8) & 255]
                      + tab2[(uncovered >> 16) & 255]
                      + tab3[(uncovered >> 24) & 255]
                      + tab4[uncovered >> 32])
                if wt > room * SCALE:
                    continue
                if uncovered.bit_count() > room * max_size:
                    continue
                scored.append((wt, uncovered))
            if not scored:
                return cap
            scored.sort()
            states = [uncovered for _, uncovered in scored[:width]]
        return cap

    upper = beam(40 if upper - lower <= 2 else 64, upper, False)
    if upper - lower >= 2:
        upper = beam(32, upper, True)
    if upper <= lower:
        return upper

    # Structures for the branch-and-bound proof: candidate order by
    # dual load, prefix sums of the largest loads and sizes, and
    # subsets sorted by dual slack for dynamic forbidding.
    loads = [sum(map(weight.__getitem__, members)) for members in elems]
    by_load = sorted((-loads[s] - 0.05 * sizes[s], s)
                     for s in range(total))
    cand_ordered = [[] for _ in range(universe)]
    for _, s in by_load:
        for element in elems[s]:
            cand_ordered[element].append(s)
    load_pref = [0]
    for load in sorted(loads, reverse=True):
        load_pref.append(load_pref[-1] + int(round(load * SCALE)))
    size_pref = [0]
    for size in sizes:
        size_pref.append(size_pref[-1] + size)
    slack_order = sorted(range(total), key=loads.__getitem__)
    neg_slack = [loads[s] - 1.0 for s in slack_order]
    slack_pref_mask = [0]
    for s in slack_order:
        slack_pref_mask.append(slack_pref_mask[-1] | BITS[s])
    all_sets = (1 << total) - 1
    best = [upper]
    bits = BITS
    bisect = bisect_left

    def search(uncovered, forbidden, depth):
        while True:
            if not uncovered:
                if depth < best[0]:
                    best[0] = depth
                return
            room = best[0] - 1 - depth
            if room <= 0:
                return
            wt = (tab0[uncovered & 255]
                  + tab1[(uncovered >> 8) & 255]
                  + tab2[(uncovered >> 16) & 255]
                  + tab3[(uncovered >> 24) & 255]
                  + tab4[uncovered >> 32])
            if wt > load_pref[room]:
                return
            if uncovered.bit_count() > size_pref[room]:
                return
            avail = all_sets ^ forbidden
            # Forbid subsets whose slack is too large for a cover
            # within the remaining budget.
            idx = bisect(neg_slack, wt / SCALE - room - 1e-9)
            if idx:
                avail &= ~slack_pref_mask[idx]
            branch_element = -1
            branch_allowed = None
            branch_degree = 999
            used_bits = 0
            packed = 0
            rest = uncovered
            while rest:
                low = rest & -rest
                element = low.bit_length() - 1
                rest ^= low
                allowed = cand_mask[element] & avail
                if not allowed:
                    return
                if not allowed & used_bits:
                    packed += 1
                    if packed > room:
                        return
                    used_bits |= allowed
                degree = allowed.bit_count()
                if degree < branch_degree:
                    branch_degree = degree
                    branch_element = element
                    branch_allowed = allowed
                    if degree == 1:
                        break
            if branch_degree == 1:
                only = branch_allowed.bit_length() - 1
                uncovered &= ~masks[only]
                depth += 1
                continue
            if room == 1:
                for s in cand_ordered[branch_element]:
                    bit = bits[s]
                    if avail & bit and masks[s] & uncovered == uncovered:
                        best[0] = depth + 1
                        return
                return
            prefix = 0
            for s in cand_ordered[branch_element]:
                bit = bits[s]
                if not avail & bit:
                    continue
                search(uncovered & ~masks[s], forbidden | prefix,
                       depth + 1)
                if best[0] <= lower:
                    return
                prefix |= bit
            return

    search(full, 0, 0)
    return best[0]


def solve_batch(data):
    """Answers for one batch file's bytes, as bytes."""
    if not data or not data.split():
        return b""
    numbers = list(map(int, data.split()))
    instances = numbers[0]
    pos = 1
    answers = []
    bits = BITS
    for _ in range(instances):
        if pos + 1 >= len(numbers):
            break
        universe = numbers[pos]
        subsets = numbers[pos + 1]
        pos += 2
        raw_masks = []
        for _ in range(subsets):
            if pos >= len(numbers):
                break
            k = numbers[pos]
            pos += 1
            mask = 0
            for j in range(pos, pos + k):
                mask |= bits[numbers[j]]
            pos += k
            raw_masks.append(mask)
        answers.append(str(solve_one(universe, raw_masks)))
    if not answers:
        return b""
    return ("\n".join(answers) + "\n").encode()


def main():
    os.environ.setdefault("MAKEFUN_INPUT_DIR", "/input")
    os.environ.setdefault("MAKEFUN_OUTPUT_DIR", "/output")
    input_dir = os.environ["MAKEFUN_INPUT_DIR"]
    try:
        names = sorted(n for n in os.listdir(input_dir)
                       if n.endswith(".in"))
    except OSError:
        names = []
    if names:
        in_name = names[0]
        with open(input_dir + "/" + in_name, "rb") as handle:
            data = handle.read()
        out_name = in_name[:-3] + ".out"
        result = solve_batch(data)
        with open(os.environ["MAKEFUN_OUTPUT_DIR"] + "/" + out_name,
                  "wb") as handle:
            handle.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.buffer.write(solve_batch(data))


if __name__ == "__main__":
    main()
