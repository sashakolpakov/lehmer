from collections import Counter
from math import isqrt

def histogram(mask, masks):
    return tuple((mask & m).bit_count() for m in masks)

def endpoint(mask, powers, p):
    total = 0
    while mask:
        bit = mask & -mask
        total += powers[bit.bit_length() - 1]
        mask ^= bit
    return total % p

bounds = masks_tested = fibers = rootchecks = supports = 0
for r in range(2, 7):
    for w in range(1, r):
        n = 2*r+1+w
        masks = [sum(1 << j for j in range(i, n, t)) for t in (r, r+1) for i in range(t)]
        center = sum(1 << j for j in range(r, r+w+1))
        h = histogram(center, masks)
        actual = {mask for mask in range(1 << n) if histogram(mask, masks) == h}
        eligible = [d for d in range(1 << w) if not d & (d >> 1)]
        def switched(d):
            out = center
            for j in range(w):
                if d & 1 << j:
                    out ^= sum(1 << (i+j) for i in (0,r,r+1,2*r+1))
            return out
        assert actual == {switched(d) for d in eligible}
        masks_tested += 1<<n
        fibers += 1
        for p in range(3, 162, 2):
            if any(p % i == 0 for i in range(2,isqrt(p)+1)):
                continue
            seen_pairs = 0
            for y in range(1, p):
                if pow(y,r,p) == 1 or pow(y,r+1,p) == 1:
                    continue
                power = [pow(y,j,p) for j in range(n)]
                C = Counter(endpoint(mask,power,p) for mask in actual)
                P = (pow(y,r,p)-1)*(pow(y,r+1,p)-1)
                B = endpoint(center, power, p)
                Q = Counter((B+P*endpoint(d,power,p))%p for d in eligible)
                assert C == Q
                seen_pairs += sum(c*(c-1) for c in C.values())
                supports += 1
            N=len(eligible)
            assert seen_pairs <= (w-1)*N*(N-1)
            rootchecks += 1
print(f'{fibers} fibers, {masks_tested} binary membership checks, {supports} modular distributions, {rootchecks} aggregate root counts')
