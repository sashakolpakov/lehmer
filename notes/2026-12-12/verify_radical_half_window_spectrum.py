"""Check rotation, interval counts and projection bounds for ordinary binary words."""
from collections import Counter
from itertools import product


def survival_counts(vertices, step, times):
    alive = set(vertices)
    sizes = [len(alive)]
    for _ in range(times):
        alive = {a for a in vertices if step(a) in alive}
        sizes.append(len(alive))
    return sizes


def binary_vertices(mark, prime, width):
    values = {0}
    power = 1
    for _ in range(width):
        values |= {(a+power) % prime for a in values}
        power = power*mark % prime
    return values


def spectral_count(vertices, mark, prime, k):
    remaining = set(vertices) - {0}
    inverse = pow(mark, -1, prime)
    starts = [z for z in remaining if z*inverse % prime not in remaining]
    result = 0
    for z in starts:
        length = 0
        while z in remaining:
            remaining.remove(z)
            length += 1
            z = z*mark % prime
        result += (length+1)//(k+1)
    while remaining:
        z = next(iter(remaining))
        length = 0
        while z in remaining:
            remaining.remove(z)
            length += 1
            z = z*mark % prime
        result += 2*(length//(2*(k+1)))+1
    return result


def check_prime(mark, prime, q, h):
    k = h*q
    order = 1
    power = mark
    while power != 1:
        power = power*mark % prime
        order += 1
    if order < 4*(k+1):
        return False
    seed = pow(mark, q, prime)
    values = binary_vertices(seed, prime, 2*h)
    c = survival_counts(values, lambda a: seed*a % prime, h+1)
    coordinates = set(product(values, repeat=q))
    sizes = survival_counts(coordinates, lambda v: (seed*v[-1] % prime,) + v[:-1], k+1)
    for j, size in enumerate(sizes):
        s, r = divmod(j, q)
        assert size == c[s]**(q-r) * c[s+1]**r
    powers = [pow(mark, j, prime) for j in range(q)]
    fibers = Counter(sum(a*b for a,b in zip(v,powers)) % prime for v in coordinates)
    max_fiber = max(fibers.values())
    assert fibers.keys() == binary_vertices(mark, prime, 2*k)
    actual = spectral_count(fibers.keys(), mark, prime, k)
    base_count = (c[h-1]-c[h])*c[h]**(q-1)
    assert 2*k*max_fiber*actual >= k*base_count - max_fiber
    return True


def native_seed():
    # Descending reduction of T^10 in the power basis of Lehmer's number.
    top = (-1,-1,0,1,1,1,1,1,0,-1)
    def shift(v):
        return tuple((v[j-1] if j else 0) + c*v[-1] for j,c in enumerate(top))
    h = 6
    zero = (0,)*10
    power = (1,)+(0,)*9
    values = {zero}
    for _ in range(2*h):
        values |= {tuple(a+b for a,b in zip(v, power)) for v in values}
        power = shift(power)
    c = survival_counts(values, shift, h)
    assert c[h]**2 > len(values)
    assert c[h-1] > c[h]
    return len(values), c[h], c[h-1]-c[h]


if __name__ == '__main__':
    tests = sum(check_prime(mark, prime, q, h)
                for prime in (43,101,257) for mark in range(2,14)
                for q in (2,3) for h in (1,2))
    y, central, paths = native_seed()
    print(f"Rotation and projection tests passed for {tests} prime cases.")
    print(f"Width 12 at Lehmer's Salem number: support {y}, six-step starts "
          f"including zero {central}, paths of length >=6: {paths}.")
