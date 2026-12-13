# A product bound for ordinary binary sums at two strides

For a prime $`p`$, let $`n=\lfloor\log_2p\rfloor`$ and let $`K(z)`$ count the distinct sums $`\sum_{j=0}^{n-1}\epsilon_j z^j`$ with $`\epsilon_j\in\{0,1\}`$. Fix $`C\ge1`$. On a set of primes of relative density one, simultaneously for integers $`a,b\le n^C`$ with $`a,b\ge1`$ and $`L=\mathop{\mathrm{lcm}}(a,b)\ge 2n/3`$, one has

```math
             K(y)\max\{K(y^a),K(y^b)\}\ \ge\ p/n^{A_C}.                 \tag{1}
```

Here $`y\in\mathbb F_p^\times`$ and $`\varphi(\mathop{\mathrm{ord}}(y^s))>n`$ for $`s=1,a,b`$. In particular every $`y`$ of order greater than $`p^{1/3}`$ qualifies for all these strides at sufficiently large primes. For $`a=\lceil\sqrt n\rceil`$ and $`b=a+1`$, order greater than $`2n^2`$ already suffices. Indeed $`\varphi(m)\ge m/(1+\log_2 m)`$ by bounding the $`j`$th distinct prime divisor below by $`j+1`$. Thus at least one of these three prescribed ordinary binary supports has size $`p^{1/2-o(1)}`$ or larger. If both powered supports are at most $`p^{1-\eta}`$, the original has size at least $`p^\eta/n^{A_C}`$.

There is a quantitative count of the exceptional primes. In $`2^n\le p<2^{n+1}`$ the number admitting even one eligible triple with product in (1) at most $`Z`$ is $`O_C(n^{B_C}Z)`$ for $`1\le Z\le2^n/8`$. The sieve below proves both assertions. A second estimate at the end gives a stronger bound when the original support is small.

## The product over a number field

Write $`S_n(\alpha)`$ for the same binary sums in a number field and $`H(\alpha)=\ln M(\alpha)`$. For every nontorsion algebraic unit $`\alpha`$ and $`L\ge2n/3`$ we claim

```math
   |S_n(\alpha)|\max\{|S_n(\alpha^a)|,|S_n(\alpha^b)|\}\ge 2^n.         \tag{2}
```

Put $`d=[\mathbb Q(\alpha):\mathbb Q]`$. If $`d\ge n`$, all the base readings are distinct. Assume $`d<n`$. Write $`d_s=[\mathbb Q(\alpha):\mathbb Q(\alpha^s)]`$, $`D=d/d_L`$, $`H=H(\alpha)`$ and $`H_s=H(\alpha^s)=(s/d_s)H`$. Put $`g=\gcd(a,b)`$. An $`a`$th-power fiber of conjugates meets $`d_a/d_g`$ distinct $`b`$th-power fibers, each of size $`d_b`$, all in a single $`L`$th-power fiber. Hence $`d_a d_b\le d_g d_L`$, and $`d_g\le g`$. The unit $`\gamma=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^L)}\alpha`$ has degree $`e\le D`$ and satisfies $`\gamma^L=(\alpha^L)^{d_L}`$. It is nontorsion and its absolute logarithmic height is $`d_L`$ times that of $`\alpha`$. In particular $`H(\gamma)=(e/D)H\le H`$. It follows that

```math
       H_aH_b\ge (L/d)D H^2\ge (7/25)^2L/d.                                \tag{3}
```

For the constant, every nontorsion unit of degree $`e`$ satisfies $`\sqrt e\,H(\gamma)\ge7/25`$. The one-sided capacity inequality gives $`1\le(3+\sqrt{10e})H(\gamma)`$ using $`\sum(\ln^+|\gamma_i|)^2\le H(\gamma)^2`$. This suffices for $`e\ge55`$. For even degrees up through 54 the published minima give $`M(\gamma)\ge1.17628`$. For odd degrees an irreducible nontorsion unit is nonreciprocal, so Smyth's lower bound exceeds $`1.32`$. Thus for $`3\le e\le54`$ we can use $`\sqrt3\ln(1.17628)>7/25`$. In degree two the minimum for a nontorsion unit is the golden ratio, by the quadratic formula. There are no degree-one nontorsion units. [One-sided capacity inequality](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth](https://doi.org/10.1112/blms/3.2.169)

For any list in a rational vector space its number of subset sums is at least its number of linearly independent subsets of positions. Induct on the list length. For a nonzero last vector $`v`$, adjoining it adds at least one point in each occupied coset of $`\mathbb Qv`$, since the old fiber is finite. Apply induction to the old list and to its projection modulo $`\mathbb Qv`$. Their independent subsets count respectively the independent subsets avoiding $`v`$ and those completed by $`v`$. A zero vector can be deleted.

Set $`r=\lfloor n/d\rfloor`$, $`s=n-rd`$. The powers of $`\alpha`$ give $`r`$ disjoint consecutive bases and a final independent block of length $`s`$. Choose any $`j`$ positions from the final block. From this starting set, an independent ordered extension by $`k`$ elements of the full bases has at least $`r^k(d-j)(d-j-1)\cdots(d-j-k+1)`$ choices. Indeed at each step every basis has at most the current rank of its columns inside the current span. Divide by $`k!`$ and sum over $`k`$ and $`j`$. This proves

```math
                  |S_n(\alpha)|\ge(r+1)^{d-s}(r+2)^s.                  \tag{4}
```

For the powered support use the finite binary atom bound $`|S_n(\beta)|\ge\exp(n I(H(\beta)))`$. Here $`I(H)=\ln2-\mathcal H(u)`$, $`\mathcal H(u)=-u\ln u-(1-u)\ln(1-u)`$, and $`u=(1-\sqrt{1-e^{-2H}})/2`$. The bound holds for every width. [Finite atom inequality and its proof](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Write $`x=n/d`$ and let $`b(x)`$ denote the linear interpolation of $`\ln(j+1)`$ at integer arguments $`j\ge1`$, divided by $`x`$. Equation (4) gives $`\ln|S_n(\alpha)|\ge n b(x)`$. Put $`c=(7/25)\sqrt{2/3}`$. From (3), $`\max(H_a,H_b)\ge c\sqrt{x}`$. The scalar inequality completing (2) is

```math
             b(x)+I(c\sqrt{x})\ge\ln2\qquad(x\ge1).                      \tag{5}
```

The interpolant is concave including its value zero at zero, so $`b`$ is decreasing. Also $`I`$ is increasing. On $`1\le x\le144`$, take intervals of width $`1/16`$ and evaluate $`b`$ at the right endpoint and $`I`$ at the left endpoint. The following outward-rounded interval certificate proves every margin exceeds $`0.0019`$.

```python
from mpmath import iv

iv.dps = 32
c = iv.mpf(7) / 25 * iv.sqrt(iv.mpf(2) / 3)
for j in range(16, 16 * 144):
    left = iv.mpf(j) / 16
    right = iv.mpf(j + 1) / 16
    k = (j + 1) // 16
    b = ((k + 1 - right) * iv.ln(k + 1) + (right - k) * iv.ln(k + 2)) / right
    a = iv.exp(-2 * c * iv.sqrt(left))
    u = a / (2 * (1 + iv.sqrt(1 - a)))
    margin = b + u * iv.ln(u) + (1 - u) * iv.ln(1 - u)
    assert margin > iv.mpf(19) / 10000
```

For $`x\ge144`$, put $`w=\sqrt{x}\ge12`$ and $`z=2cw\ge0.457w`$. Then $`u\le e^{-z}/2`$ and
$`x\mathcal H(u)\le w^2(1+\ln2+0.457w)e^{-0.457w}/2`$.
The right-hand side decreases for $`w\ge12`$ by logarithmic differentiation (the logarithmic derivative is at most $`3/w-0.457`$). At twelve it is less than three, using $`e^{5.484}>200`$ and $`\ln2<1`$. Since $`xb(x)\ge\ln x\ge\ln144>3`$, this proves the remaining range.

## Transferring actual support sizes through a common marked factor

In the dyad above, consider **all** first and second exponents $`i,j\le n^C`$. Draw $`F`$ as the difference of two independent uniform binary words of length $`n`$. When it is nonzero, remove its initial monomial and normalize its leading sign, obtaining $`F_0`$. For each irreducible factor $`P`$ of $`F_0(X^i)`$ fix a complex root $`\alpha`$. Choose one canonical binary representative for each distinct value in $`S_n(\alpha^j)`$, for instance the lexicographically first. Independently draw two representatives uniformly from that set, with replacement, and take their polynomial difference $`G`$. This second distribution depends on $`P,j`$ and is fixed before the prime is observed. Its native collision probability is precisely $`1/|S_n(\alpha^j)|`$.

Charge a prime for divisibility of $`\mathop{\mathrm{Res}}(P,G(X^j))`$ only when $`G(\alpha^j)\ne0`$. Every charged resultant is a nonzero integer. All first factors have degree at most $`ni`$, are monic unit polynomials and satisfy $`M(P)\le M(F_0(X^i))=M(F_0)\le\sqrt n`$. The logarithm of the absolute resultant is bounded by $`\deg(P)\ln n+nj\ln M(P)`$, by bounding the signed word on each conjugate. Each such integer has only polynomially many dyadic prime divisors. There are polynomially many exponents and factors for each realization. Summing the expected charges over $`i,j,P`$ yields nonnegative $`E_p`$ with $`\sum_{2^n\le p<2^{n+1}}E_p\le n^{B_C}`$.

Fix a triple and put $`K_0=K(y)`$, $`K_1=K(y^a)`$ and $`K_2=K(y^b)`$. Set $`Z'=K_0\max(K_1,K_2)`$. Choose first exponent $`i`$ at the smallest of the three supports, of size $`K_*`$. Then $`K_* K_k\le Z'`$ for each $`k`$. If $`Z'\le2^n/8`$, the probability of a nonzero first return is at least $`1/K_*-2^{-n}\ge1/(2K_*)`$. Every such return permits a deterministic choice of $`P`$ marked at $`y`$ modulo $`p`$. It is nontorsion. Indeed a cyclotomic choice would make $`y^i`$ a reduced root of a cyclotomic factor of $`F_0`$, forcing $`\varphi(\mathop{\mathrm{ord}}(y^i))\le\deg F_0<n`$.

Condition on this return and choice. If $`|S_n(\alpha^j)|>2K(y^j)`$, independent canonical representatives have modular collision probability at least $`1/K(y^j)`$ by Cauchy–Schwarz. Hence with probability at least $`1/(2K(y^j))`$ they produce a charged nonnative collision. If $`E_p<1/(12Z')`$, the conditional probability that **some** one of the three native supports exceeds twice its corresponding modular support is strictly less than one, by summing the bounds $`4K_*K(y^j)E_p`$. A single nontorsion $`\alpha`$ therefore transfers all three supports. Equation (2) gives $`2^n\le4Z'`$, a contradiction. Consequently each prime with $`Z'\le Z\le2^n/8`$ consumes $`E_p\ge1/(12Z)`$. This proves the claimed count. Taking $`Z=2^{n+1}/n^{A_C}`$ with $`A_C>B_C+3`$ discards a density-zero set of primes and proves (1).

## A smaller fixed proportion where the product estimate fails

There are deterministic consecutive strides $`a_n,b_n\sim\sqrt{n/24}`$ and a positive-density set of primes carrying a mark $`y`$ of order greater than $`p^{1/3}`$ with
```math
           K(y)\max(K(y^{a_n}),K(y^{b_n}))\le p^{159/160}.
```
Thus a lower bound of order $`n`$ on the least common multiple has mathematical content even when the constant and both strides are fixed in advance for each dyad.

Let $`\theta`$ be the real root of $`X^3-X-1`$. For $`m=24`$ the ordinary binary sum count is exactly $`17490`$. The following calculation uses integer coordinates in the basis $`1,\theta,\theta^2`$. The last check uses $`\theta<53/40`$, which follows by evaluating its polynomial.

```python
points = {(0, 0, 0)}
a, b, c = 1, 0, 0
for _ in range(24):
    points |= {(x + a, y + b, z + c) for x, y, z in points}
    a, b, c = c, a + c, b
assert len(points) == 17490
assert 17490**20 * 53**480 < 2**477 * 40**480
```

For every width $`m`$, one also has $`|S_m(\theta)|\le257\theta^m`$. Indeed the two other conjugates have modulus $`\theta^{-1/2}<7/8`$. At both, the difference of any two binary words has modulus less than eight. Its nonzero integral norm separates distinct real endpoints by more than $`1/64`$. Their interval has length at most $`\theta^m/(\theta-1)<4\theta^m`$.

Take $`W=\mathop{\mathrm{lcm}}(1,\ldots,\lfloor\ln n/8\rfloor)`$ and round $`\sqrt{n/24}`$ up to a multiple of $`W`$. Add one and two respectively to that multiple to obtain $`a_n,b_n`$. Their product $`L`$ is at least $`n/24`$ and asymptotic to it. The only prime power in $`L`$ above a prime at most $`\lfloor\ln n/8\rfloor`$ is two. At all but a density-zero set of primes, $`L/2`$ is coprime to $`p-1`$ by Brun–Titchmarsh summed over its large prime divisors. On a positive-density set of split primes reduce $`\sqrt\theta`$ and take the unique $`(L/2)`$th root $`y`$. Then $`y^L=\bar\theta`$, and its order exceeds $`p^{1/3}`$ after a density-zero exception by the norm sieve on $`\theta^j-1`$. [Split-prime construction with its dyadic estimates](the-sharp-number-and-spacing-of-integer-strides-with-small-binary-support.md#constructions-attaining-the-count-and-the-run-exponent)

Each exponent class modulo $`L`$ has at most 24 sites, giving $`K(y)\le17490^L`$. For $`j=a_n,b_n`$ there are $`L/j=O(\sqrt n)`$ classes in the powered word, giving $`K(y^j)\le257^{L/j}\theta^n`$. Hence the upper exponential rate in base two of the product is at most $`(\log_2 17490)/24+\log_2(53/40)<159/160`$ by the exact integer check.

## When the original has a small exponential rate

On a density-one prime set there is a sharper consequence. Put $`h=n^{-1}\ln K(y)`$ and suppose $`0<h\le h_*`$ for a sufficiently small absolute constant $`h_*`$. The original order and the polynomial upper cutoff on the strides are as above. Uniformly for every $`a,b`$ with $`L\ge2n/3`$ one has

```math
   \ln\frac{2^n}{\max(K(y^a),K(y^b))}
        \ll_C \ln(2n)+\frac{n h^2}{\ln(1/h)}.                            \tag{6}
```

To see this, apply the canonical representative transfer just at exponent one. Outside a density-zero prime set $`E_p\le n^{B_C+3}/p`$, hence $`K(y)^2 E_p=o(1)`$ in this range. The same conditioning gives a marked unit polynomial with $`|S_n(\alpha)|\le2K(y)`$. The native atom bound and $`I(H)\sim H`$ at zero give $`H\ll h`$, since $`nh\ge\ln2`$. The $`d`$ consecutive independent sites give $`d\ll nh`$ (the case $`d\ge n`$ is excluded). Now (4) improves this to $`d\ll nh/\ln(1/h)`$ by using $`\lfloor n/d\rfloor+1\ge n/d`$.

Use a dyadic grid of bounds $`h\le h'\le2h`$ between $`(\ln2)/n`$ and $`2h_*`$. At each level include all monic irreducible nontorsion unit polynomials of degree $`d\le C_1 n h'/\ln(1/h')`$ and log measure $`H\le C_2 h'`$, for suitable absolute constants. The Dubickas–Konyagin polynomial count in each occupied degree is $`\exp(O(dh'+\sqrt d))`$. The unit inequality $`dH^2\ge1/16`$ gives $`\sqrt d\ll dh'`$ there. Summing over degrees bounds this list size $`J`$ by $`\exp(O(\ln(2n)+n(h')^2/\ln(1/h')))`$. [Uniform polynomial count, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

For each listed $`P`$ and exponent $`j\le n^C`$ take the canonical representative difference above and charge its nonnative resultants, now with weight $`1/J`$ for every member of the nonempty list. Summing over all levels and exponents again has polynomial dyadic budget. Markov therefore gives a common density-one prime set with charge at most $`n^{O_C(1)}/p`$. For the chosen $`P`$ and each $`j`$, regardless of its finite support, this implies

```math
      1/K(y^j)\le 1/|S_n(\alpha^j)|+J n^{O_C(1)}/p.
```

Equation (3) selects $`j\in\{a,b\}`$ with $`H_j\ge c\sqrt{n/d}\gg\sqrt{\ln(1/h)/h}`$. Its native deficit $`\ln 2-I(H_j)`$ is $`O((1+H_j)e^{-2H_j})`$, which is $`O(h^2/\ln(1/h))`$. Insert these inequalities into the reciprocal support bound and use $`2^n\le p`$. This proves (6).

The same estimate (6) already holds for considerably smaller strides when $`h`$ is small. There is an absolute $`c_0>0`$ such that it suffices to have

```math
          L\ge n\exp[-c_0 h^{-1/3}\ln(1/h)].                              \tag{7}
```

Indeed the common original unit above satisfies $`H\ll h`$. Its relative norm $`\gamma`$ has degree $`e`$ and $`H(\gamma)\le H`$. Dobrowolski's bound gives $`H(\gamma)\gg (\ln\ln e/\ln e)^3`$ at large degree. Small $`h`$ forces $`e`$ large by the fixed-degree minimum. Inverting the bound gives $`\ln e\gg h^{-1/3}\ln(1/h)`$: if $`t=\ln e`$, then $`t/\ln t\gg h^{-1/3}`$, first giving $`\ln t\gg\ln(1/h)`$ and then the stated inequality. Also $`eH(\gamma)^2\ge\sqrt e`$ at sufficiently large degree by the same bound. Thus $`DH^2\ge\exp(c_1h^{-1/3}\ln(1/h))`$ for some absolute $`c_1>0`$. In (3) keep $`(L/d)DH^2`$ before taking the numerical lower bound. Since $`d\le n`$, (7) with $`c_0<c_1/2`$ makes the larger powered height at least $`\exp((c_1/4)h^{-1/3}\ln(1/h))`$. Its binary entropy deficit is then $`O(h^2/\ln(1/h))`$ and the same catalogue transfer proves (6). Consequently for a sequence of original rates tending to zero, the near-full conclusion already begins at consecutive strides of size $`o(\sqrt n)`$ with the onset specified by (7). [Explicit Dobrowolski bound](https://arxiv.org/abs/1211.3110)

In particular, for each sufficiently small fixed $`\eta>0`$, if both powered supports are at most $`p^{1-\eta}`$, (6) gives $`h\gg_C\sqrt{\eta\ln(1/\eta)}`$ for all sufficiently large eligible primes in this set. At the same time (1) and (6) allow a subexponential original support when a powered support is almost full. Establishing a positive rate at the original multiplier in that regime is the remaining Lehmer question.

## The remaining question with every larger stride nearly full

Fix $`C\ge1`$ and any prescribed integers $`Q(n)\to\infty`$, with $`Q(n)\le n^C`$. There is a constant $`A=A(C)`$ for which Lehmer's conjecture is equivalent to the following restricted finite-group statement. There exist $`a>0`$ and a density-one set of primes such that all sufficiently large primes in the set have this property. Every $`y`$ of order greater than $`p^{1/3}`$ satisfying

```math
       K(y^q)\ge p/n^A\qquad\text{for every integer }Q(n)\le q\le n^C
```

also satisfies $`K(y)\ge p^a`$. For instance one may take $`Q(n)=\lceil\ln\ln(n+3)\rceil`$. For a fixed lower endpoint $`Q_0`$ there is an elementary positive exponent. Embed the powered word in the $`Q_0n`$ consecutive original sites, and split those sites into $`Q_0`$ consecutive blocks of length $`n`$. This gives $`K(y^{Q_0})\le K(y)^{Q_0}`$, so the powered hypothesis already forces $`K(y)\ge(p/n^A)^{1/Q_0}`$. Allowing the lower endpoint to tend to infinity arbitrarily slowly gives the equivalence above.

Lehmer implies the unrestricted estimate at $`y`$ by the finite-field theorem. For the converse, if Lehmer fails, fix $`a>0`$ and a nontorsion algebraic unit $`\alpha`$ with $`M(\alpha)<2^a`$. On a positive-density set of split primes, reduce $`\alpha`$ to $`y`$ of order greater than $`p^{1/3}`$ using the fixed-unit norm sieve. The standard lattice box at the conjugates gives $`K(y)\le O_\alpha((1+n)^{\deg\alpha}M(\alpha)^n)<p^a`$ eventually. [Finite-field implication, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3) · [Conjugate box and high-order reductions](the-sharp-number-and-spacing-of-integer-strides-with-small-binary-support.md#constructions-attaining-the-count-and-the-run-exponent)

Choose a conjugate of modulus $`R>1`$. For every $`q\ge q_0(\alpha)`$ we have $`R^q\ge2`$ and each nonzero signed polynomial at that conjugate power has its leading term strictly larger in modulus than the sum of the moduli of its lower terms. All $`2^n`$ native words at $`\alpha^q`$ are thus distinct. Apply the resultant charge to the single fixed minimal polynomial at all $`q\le n^C`$. Summing the charges of a random pair of binary words over all dyadic primes costs at most $`O_\alpha(n^{2C+2})`$ by the root-product estimate above. Outside a density-zero set of primes the total charge per prime is at most $`n^{2C+5}/p`$. At each marked reduction and each $`q\ge q_0(\alpha)`$ the fair collision probability is at most $`2^{-n}+n^{2C+5}/p`$. Cauchy–Schwarz therefore gives $`K(y^q)\ge p/n^A`$ for every such $`q\le n^C`$, with $`A=2C+6`$. Eventually $`Q(n)\ge q_0(\alpha)`$. These primes contradict the restricted statement at the selected $`a`$.

The same argument gives an unconditional example with a fixed start to the powered tests. For the plastic number $`\theta`$, $`\theta^3>2`$. On a positive-density set of primes a high-order reduction $`y`$ has $`K(y)\le257\theta^n`$, while $`K(y^q)\ge p/n^A`$ simultaneously for every integer $`3\le q\le n^C`$.
