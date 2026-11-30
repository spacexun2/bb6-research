"""Check the local overlap bound directly on the integer Manhattan lattice.

A center c covering a point h in H has distance 0 or k from h. By the
triangle inequality, |c|_1 <= |h|_1 + |c - h|_1 <= k + 2. Centers that
cover no point of H can be removed from any family without increasing its
overlap, so searching the diamond of radius k + 2 suffices.
"""


def diamond(radius):
    for x in range(-radius, radius + 1):
        y_limit = radius - abs(x)
        for y in range(-y_limit, y_limit + 1):
            yield x, y


def sphere(radius):
    return [(x, y) for x, y in diamond(radius) if abs(x) + abs(y) == radius]


def coverage_mask(center, points, k, *, include_center=False):
    cx, cy = center
    mask = 0
    for bit, (x, y) in enumerate(points):
        distance = abs(x - cx) + abs(y - cy)
        if distance == k or (include_center and distance == 0):
            mask |= 1 << bit
    return mask


def check(k):
    targets = sphere(2)
    boundary = sphere(k)
    all_targets = (1 << len(targets)) - 1
    overlap_cap = 3
    candidates = 0
    kept = 0
    states = {(0, 0)}

    for center in diamond(k + 2):
        if center == (0, 0):
            continue
        target_mask = coverage_mask(center, targets, k, include_center=True)
        if not target_mask:
            continue
        candidates += 1
        overlap_mask = coverage_mask(center, boundary, k)
        if overlap_mask.bit_count() > overlap_cap:
            continue
        kept += 1

        # Old states omit this center. Extend each once to include it.
        # Overlap only grows under union, so a pruned state cannot recover.
        additions = set()
        for covered, overlap in states:
            combined_overlap = overlap | overlap_mask
            if combined_overlap.bit_count() <= overlap_cap:
                additions.add((covered | target_mask, combined_overlap))
        states.update(additions)

    assert all(covered != all_targets for covered, _ in states), (
        f"k={k}: a family covers H with at most {overlap_cap} overlaps"
    )

    positive = (k - 2, 0)
    negative = (-(k - 2), 0)
    witness_targets = coverage_mask(
        positive, targets, k, include_center=True
    ) | coverage_mask(
        negative, targets, k, include_center=True
    )
    witness_overlap = coverage_mask(positive, boundary, k) | coverage_mask(
        negative, boundary, k
    )
    overlap_count = witness_overlap.bit_count()
    assert witness_targets == all_targets, f"k={k}: witness misses points of H"
    assert overlap_count == 4, f"k={k}: witness has {overlap_count} overlaps"

    print(
        f"k={k:2d} candidates={candidates:3d} kept={kept:2d} states={len(states):3d} "
        f"PASS (no cover with <= {overlap_cap} overlaps, "
        f"witness covers H with {overlap_count})"
    )


if __name__ == "__main__":
    for distance in range(4, 25, 2):
        check(distance)
