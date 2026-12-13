"""Check binary sliding-window survival and recovery using exact arithmetic."""

from fractions import Fraction
from itertools import product


class PowerRing:
    """Represent integer polynomials modulo a monic relation by coefficient tuples."""

    def __init__(self, relation):
        self.relation = relation
        self.zero = (0,) * len(relation)
        self.one = (1,) + self.zero[1:]

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def negate(self, a):
        return tuple(-x for x in a)

    def advance(self, a):
        return tuple(x + a[-1]*c for x, c in zip((0,) + a[:-1], self.relation))


class PrimeRing:
    def __init__(self, prime, mark):
        self.prime = prime
        self.mark = mark
        self.zero = 0
        self.one = 1

    def add(self, a, b):
        return (a+b) % self.prime

    def negate(self, a):
        return -a % self.prime

    def advance(self, a):
        return a*self.mark % self.prime


class Windows:
    def __init__(self, ring, n):
        self.n = n
        self.words = [ring.zero]
        power = ring.one
        for _ in range(n):
            self.words += [ring.add(v, power) for v in self.words]
            power = ring.advance(power)
        self.points = list(dict.fromkeys(self.words))
        index = {a: i for i, a in enumerate(self.points)}
        self.arrows = []
        for outgoing in (0, 1):
            arrows = []
            for a in self.points:
                shift = ring.advance(a)
                if outgoing:
                    shift = ring.add(shift, ring.negate(power))
                arrows.append((index.get(shift, -1), index.get(ring.add(shift, ring.one), -1)))
            self.arrows.append(arrows)
        self.word_ids = [index[a] for a in self.words]
        self.index = index

    def check(self, bits):
        n = self.n
        schedule = int(''.join(map(str, bits)), 2)
        common = [n]*len(self.points)
        for word, index in enumerate(self.word_ids):
            common[index] = min(common[index], n-(word ^ schedule).bit_length())

        cases = []
        for k in range(n+1):
            some = [True]*len(self.points) + [False]
            every = some.copy()
            for bit in reversed(bits[:k]):
                edges = self.arrows[bit]
                some = [some[a] or some[b] for a, b in edges] + [False]
                every = [every[a] and every[b] for a, b in edges] + [False]
            survivors = {i for i, yes in enumerate(some[:-1]) if yes}
            all_survive = {i for i, yes in enumerate(every[:-1]) if yes}
            start = (schedule >> (n-k)) << (n-k)
            canonical = set(self.word_ids[start:start+(1 << (n-k))])
            assert canonical <= all_survive <= survivors
            delay = max(0, k - min(common[i] for i in survivors))
            j = k-delay
            start_wider = (schedule >> (n-j)) << (n-j)
            wider = set(self.word_ids[start_wider:start_wider+(1 << (n-j))])
            assert survivors <= wider
            assert len(wider) == len(set(self.words[:1 << (n-j)]))
            cases.append((survivors, delay))
        return cases


def check_sources():
    # beta^2=beta+1; its positive embedding satisfies 1/(beta-1)=beta.
    windows = Windows(PowerRing((1, 1)), 13)
    golden_cases = windows.check((0,)*13)
    assert max(delay for _, delay in golden_cases) <= 1

    # beta^4=1-beta^2 has a conjugate i*sqrt(golden ratio).
    # Phase pi/4 gives both projections magnitude 1/sqrt(2) in each period.
    windows = Windows(PowerRing((1, 0, -1, 0)), 14)
    signs = (1, 1, 0, 0)
    bits = tuple(signs[j % 4] for j in reversed(range(14)))
    lower = Fraction(127, 100)
    assert lower**4 - lower**2 - 1 < 0
    assert lower**10 * (lower-1) > 2*Fraction(10, 7)
    complex_cases = windows.check(bits)
    assert max(delay for _, delay in complex_cases) <= 10

    # beta^3=1-beta^2 gives a genuine nonzero cycle for the all-zero rule.
    sizes = []
    for n in (4, 7, 10, 13):
        native = PowerRing((1, 0, -1))
        windows = Windows(native, n)
        survivors, delay = windows.check((0,)*n)[-1]
        assert windows.index[native.one] in survivors and delay == n
        sizes.append(len(survivors))
    return len(golden_cases), len(complex_cases), sizes


def check_prefix_intersections(windows):
    n = windows.n
    sizes = [len(set(windows.words[:1 << j])) for j in range(n+1)]
    for k in range(1, n+1):
        improving = [0]
        for width in range(k, n+1):
            # eta=1/2; look at the compressed recurrence on its improving indices.
            if 2*(sizes[width]-sizes[width-1]) >= sizes[width-k]:
                improving.append(width)
                if len(improving) > k:
                    assert 2*(sizes[width]-sizes[improving[-2]]) >= sizes[improving[-k-1]]
                continue
            words = windows.words[:1 << width]
            opposite = (set(words[1 << (width-1):]), set(words[:1 << (width-1)]))
            for top in range(1 << k):
                start = top << (width-k)
                prefix = set(words[start:start+(1 << (width-k))])
                assert 2*len(prefix & opposite[top >> (k-1)]) > sizes[width-k]


def check_first_lehmer_gap():
    polynomial = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
    low = Fraction(117628, 100000)
    high = Fraction(117629, 100000)
    def evaluate(t):
        return sum(c*t**j for j, c in enumerate(polynomial))
    assert evaluate(low) < 0 < evaluate(high)
    assert high**10 * (high-1) < 1 < low**11 * (low-1)
    candidates = matches = 0
    for degree in range(11, 33):
        low_powers = [low**j for j in range(degree+1)]
        short_sum = sum(high**j for j in range(degree-10))
        # A second long-word digit in the top eleven sites costs too much.
        assert short_sum < low_powers[degree] + low_powers[degree-10]
        coefficients = [int(j==degree)-int(j<degree-10) for j in range(degree+1)]

        def search(j, budget):
            nonlocal candidates, matches
            if budget < 0:
                return
            if j >= 0:
                for deficit in range(3):
                    coefficients[j] = deficit-1
                    search(j-1, budget-deficit*low_powers[j])
                return
            candidates += 1
            remainder = coefficients.copy()
            for i in reversed(range(degree-9)):
                leading = remainder[i+10]
                for offset, coefficient in enumerate(polynomial):
                    remainder[i+offset] -= leading * coefficient
            if not any(remainder):
                assert degree == 32
                assert {i for i, c in enumerate(coefficients) if c > 0} == {0, 1, 2, 32}
                assert {i for i, c in enumerate(coefficients) if c < 0} == set(range(5, 10)) | set(range(11, 22))
                matches += 1

        search(degree-11, short_sum-low_powers[degree])
    assert matches == 1
    return candidates



def check_amplified_gap():
    prime, x = 137, 47
    assert next(i for i in range(1, prime) if pow(x, i, prime) == 1) == 136
    windows = Windows(PrimeRing(prime, x), 7)
    sizes = [len(set(windows.words[:1 << i])) for i in (5, 6, 7)]
    assert sizes == [32, 62, 91]
    lower = set(windows.words[:32])
    differences = {(a-b) % prime for a, b in product(lower, repeat=2)}
    assert pow(x, 6, prime) not in differences
    assert (2*x**6 - (2 + 2*x + 2*x**2 + 2*x**3 + x**4)) % prime == 0



def check_prime_fields():
    checked = 0
    for p in (7, 11, 13, 17):
        n = p.bit_length()-1
        for x in range(1, p):
            windows = Windows(PrimeRing(p, x), n)
            check_prefix_intersections(windows)
            for bits in product((0, 1), repeat=n):
                windows.check(bits)
                checked += 1
    return checked


if __name__ == '__main__':
    golden, complex_count, counterexamples = check_sources()
    finite = check_prime_fields()
    candidates = check_first_lehmer_gap()
    check_amplified_gap()
    print(f"Exactly one maximal-gap relation through degree 32 in {candidates} signed candidates.")
    print(f"{finite} finite-field schedules passed at every depth.")
    print(f"{golden} golden and {complex_count} nonreal-expanding depth bounds passed.")
    print(f"All-zero reciprocal-plastic counterexamples have {counterexamples} surviving starts.")
