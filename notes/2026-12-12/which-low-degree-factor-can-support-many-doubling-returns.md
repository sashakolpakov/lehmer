# Which low-degree factor can support many doubling returns

Fix $0<a<1$. At an odd prime $p$ put $n=\lceil\log_2p\rceil$, take $x\in\mathbb F_p^\times$ and write $U_x(h)=\prod_{j<n}|\cos(\pi hx^j/p)|$. For $1\le k\le n$ count the nonzero $h$ for which

```math
          U_x(2^i h)\ge e^{-1}p^{-a}\qquad (0\le i\lt k).
```

Call this count $R_k$. It bounds the count of complete doubling runs in any log-amplitude band $[a\log p,a\log p+w]$ of width $0<w\le1$. We use three consequences of such a run.

- At **every prime and every multiplier**, let $H=\lfloor c 2^{(1-a)k/4}\rfloor$ for an absolute small $c>0$, and let $b_H$ be the largest number of sites in $[0,n)$ on which the sums with digits $0,\ldots,H$ are all distinct modulo $p$. For $k\ge k_a$ one has

  ```math
                      R_k/p\ll_a e^{-c_a k b_H}.                       \tag{1}
  ```

- Fix a dyad $[X,2X)$ and write $`n_*=\lceil\log_2(2X)\rceil`$. There are constants $c_a,C_a>0$ such that, for $1\le E\le c_a\log X$ and $k_a\le k\le n$, all but $`n_*^{O_a(1)}\exp(C_aE)`$ dyadic primes satisfy the following statement. At any $x$ of order at least $n^2$ with $R_k\ge p e^{-E}$, there is a primitive irreducible polynomial $P$ marking $x$ whose complex roots are nontorsion algebraic units, with

  ```math
        (\deg P) k \ll_a E+1,\qquad n\log M(P)\ll_a E+1.             \tag{2}
  ```

  Here marking means $P(x)=0\bmod p$. The same exceptional set size suffices simultaneously for all integer run lengths $k$ at a given $E$. In particular if $k\ge\log(2n)$ and $c_a$ is sufficiently small, the complete equality partition of the original binary word at $x$ agrees with that at a root of $P$.

- Put $G(t)=(\log\log(e^e+t)/\log(e^e+t))^3$. For any fixed choice of run lengths $`k_a\le k=o(n_*)`$ per dyad, the bound

  ```math
              R_k/p\le \exp[-c'_a n_* G(n_*/k)]                      \tag{3}
  ```

  holds at every eligible multiplier of every prime outside $X^{o(1)}$ exceptions in the dyad. For example $`k\asymp n_*/(\log n_*)^B`$ with fixed $B>0$ gives a saving of order $`n_*(\log\log\log n_*/\log\log n_*)^3`$ in the log count. The single-visit dissociation estimate supplies the scale $`n_*G(n_*)`$. Bound (3) sharpens that scale when $`n_*/k`$ grows sufficiently slowly. At $k$ proportional to $n$ the elementary sine-product estimate already saves a power at every prime. At polynomially shorter runs of length $o(n^{1/3})$, a uniform fixed power saving on a density-one set of primes would imply Lehmer's conjecture. [Single-visit dissociation estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md) · [Long and short doubling runs](when-a-doubling-orbit-stays-in-one-fourier-interval.md)

## A positive fraction of the sites occupy a short arc

Let $m=2^k$ and $\nu=(1-a)/4$. By repeated angle doubling the magnitude of the normalized length-$`m`$ geometric sum is

```math
  |D_m(t)|=\prod_{i\lt k}|\cos(2^i\pi t)|
        =\frac{|\sin(\pi mt)|}{m|\sin(\pi t)|}
        \le\min\big(1,(m|\sin\pi t|)^{-1}\big).
```

The definition at integers is by continuity. At a returning $h$, $\sum_{j<n}-\log|D_m(hx^j/p)|\le k(a\log p+1)$. Every site with $|\sin(\pi hx^j/p)|>m^{-\nu}$ contributes at least $(1-\nu)k\log2$, and the other terms are nonnegative. Since $\log p\le n\log2$, at least $\alpha n$ sites satisfy $|\sin(\pi hx^j/p)|\le m^{-\nu}$, for example with $\alpha=(1-a)/2$ once $p$ is large enough. In particular those phases have distance at most $m^{-\nu}/2$ from zero. This positive-fraction conclusion uses the upper bound one on each geometric sum.

Take any set $T\subset[0,n)$ of $b$ sites independent for the digits $0,\ldots,H$. For that returning $h$, at least a constant fraction depending only on $a$ of the $2n-1$ translates $T+t$, $1-n\le t\le n-1$, contain at least $\alpha b/4$ short-arc sites. Indeed each of the original short-arc sites occurs in exactly $b$ translates. The average number of hits is at least $\alpha b/2$ and each translate has at most $b$. Including tested sites outside the original word can only increase the count. At uniform $h$ the arc-hit distribution for a full translate is the same as for $T$, since multiplication by $x^t$ permutes the field.

For a prescribed subset $J\subset T$ the probability of simultaneous arc hits on $J$ is at most $(C/H)^{|J|}$. Use the Fejér kernel of degree $H$, with integral one, which is at least $c' H$ when the distance to zero is at most $m^{-\nu}/2$ for the stated choice of $H$. In the product of kernels only the constant Fourier tuple survives the average over $h$, since a nonzero relation with coefficient magnitudes at most $H$ is the difference of two digit words on $T$. There are at most $2^b$ choices of a subset of size $\lceil\alpha b/4\rceil$. Thus the arc-hit probability at a translate is at most $2^b(C/H)^{\lceil\alpha b/4\rceil}$. Averaging the indicators over translates and using the positive fraction at every returning $h$ proves (1) upon increasing $k_a$. No factor representing the number of windows is lost.

## The degree of a specified factor at every prime

There is a per-multiplier application of (1) with no exceptional primes. Suppose $P$ is a primitive irreducible integral polynomial of degree $d$ with $P(x)=0\bmod p$. Allow the polynomial to vary with the prime. If, for fixed $\epsilon>0$,

```math
                d[\log(2d)+\log M(P)]\le(1-\epsilon)\log p,
```

then uniformly for all sufficiently large primes and $k\ge k_a$ one has

```math
         R_k/p\ll_a\exp[-c_a\min(kd,\epsilon\log p)].                  \tag{4}
```

Indeed the averaging proof works unchanged with any smaller integer kernel degree $H'\le H$. Choose $H'$ with $\log H'\asymp_a\min(k,\epsilon\log p/d)$ and $d\log H'\le\epsilon\log p/2$. It can be bounded below by a sufficiently large constant depending only on $a$, on increasing $k_a$ and taking $p$ large depending on $\epsilon,a$: the hypothesis forces $(\log p)/d\to\infty$ uniformly. The first $d$ sites fit in the word. Every nonzero integer polynomial $W$ of degree less than $d$ and height at most $H'$ has a nonzero resultant with $P$, and

```math
      \log|\mathrm{Res}(P,W)|\le d\log(dH')+(d-1)\log M(P)<\log p.
```

Therefore these $d$ powers are independent for the digits $0,\ldots,H'$ at $x$. Applying the translated-set bound with $T=[0,d)$ proves (4). In particular degrees at least a fixed positive multiple of $(\log p)/k$ within this range already yield a fixed power saving for every reducing root.

If $P$ is a nontorsion unit polynomial with $d\log n+(n-1)\log M(P)<\log p$, the same norm bound lifts every signed binary equality at the full width. The single-visit dissociation inequality and the native rank estimate then also give $R_k/p\le \exp[-c_a n\min(1,\log M(P))]$. When both hypotheses hold, the exponent of the rarity bound is therefore $\gg_{a,\epsilon}\min(n,n\log M(P)+kd)$, up to a constant prefactor. [Native binary rank](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) · [Single-visit concentration](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md)

## A low-degree integer relation at every rich multiplier

Suppose $R_k\ge p e^{-E}$. Equation (1) implies $b_H\ll_a(E+1)/k$. Also $b_H\ge1$ since $H<p$, so $k\ll_a E+1$. Independently, every returning frequency is already a single-visit frequency. The exponential tail at fixed distance below the usual log loss implies that the largest ordinary binary dissociated set has size $b_1\ll_a E+1$. In its centered notation, the displacement of $\log U_x(h)/n$ above its mean is at least $(1-a)\log2-O(1/n)$. [Exponential tail in terms of binary dissociation, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md)

Under $E\le c_a\log X$ the first $b_H+1$ positions belong to the word and admit a nonzero modular relation. After removing an initial monomial and the coefficient gcd, obtain a primitive integer polynomial $F$ of degree at most $C_a(E+1)/k$, coefficient magnitudes at most $H$, and nonzero constant term. Its content is prime to $p$ because $H<p$. At each prime the number of possible such $x$ is at most $`n_*^{O(1)}e^{O_a(E)}`$, by counting these polynomials and their roots. The bound on the degree is independent of a prime sieve.

## Controlling the measure of one marked factor

Count the same polynomials before choosing the prime. For each $k$ with possible rich marks the number of coefficient lists is at most $(2H+1)^{1+C_a(E+1)/k}\le e^{C'_a(E+1)}$ since $k\ll_a E+1$. There are at most $`n_*`$ run lengths and two word widths in the dyad. For each listed $F$, choose each of its distinct primitive irreducible factors $P$ in turn. One will mark any root $x$ of $F$ by Gauss's lemma.

For each relevant width $n$, if the powers of a complex root of $P$ have a binary dissociated subset of size $B=\lfloor C''_a(E+1)\rfloor+1$ within $[0,n)$, fix one such subset. Choose $C''_a$ larger than the constant in the bound for $b_1$, and take $c_a$ small enough that $B\le n$. There are at most $3^B$ nonzero signed polynomials $W$ supported on the subset. Each has a nonzero integer resultant with $P$. At any rich mark of $P$ at least one of these $W$ vanishes at $x$ because the modular rank is less than $B$. The prime then divides that resultant, whose size satisfies

```math
      \log|\mathrm{Res}(P,W)|\le(\deg P)\log n+n\log M(P).
```

The bound follows by $|W(z)|\le n\max(1,|z|)^{n-1}$ at each complex root, including the leading coefficient through the measure. Also $`\log M(P)\le\log M(F)\le\log((1+\deg F)H)\ll_a k+\log(2n_*)`$. Thus each nonzero resultant has polynomially many prime divisors in the dyad. Counting the coefficient lists, factors, widths and signed words gives at most $`n_*^{O_a(1)}e^{C_aE}`$ exceptional primes.

At every other prime every marked factor in the chosen host has native binary rank less than $B$. A nonunit root has full native binary rank, since a trimmed nonzero binary-word difference has both end coefficients equal to signs. A cyclotomic factor $\Phi_q$ marking $x$ has $\mathrm{ord}_p x\mid q$. Thus for $\mathrm{ord}_p x\ge n^2$, its degree $\varphi(q)\ge\sqrt{q/2}\ge n/\sqrt2$ exceeds the degree bound on $F$, on reducing $c_a$. The elementary totient inequality follows by multiplying $\varphi(q)^2/q$ over prime powers, where only $2^1$ contributes a factor smaller than one. Finally the uniform native rank of a nontorsion unit of log Mahler measure $H_P$ is at least $c n\min(1,H_P)$. Choosing $c_a$ sufficiently small forces $nH_P\ll_a E+1$, proving (2). [Native binary rank bound at every width](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

For $k\ge\log(2n)$, (2) gives $(\deg P)\log n+n\log M(P)\le C_a(E+1)<\log p$. Consequently any width-$`n`$ signed difference which is nonzero at the native root has nonzero resultant of magnitude less than $p$, and cannot vanish at $x$. Every native equality reduces by divisibility. This proves faithfulness for the entire original binary word at such a mark.

To obtain (3), choose $`E=c'_a n_*G(n_*/k)`$ with $c'_a$ sufficiently small. Then $E\to\infty$, $`E=o(n_*)`$ and the exceptions have size $X^{o(1)}$. If a rich mark remained, the degree in (2) would be $`O_a(n_*/k)`$. Dobrowolski's bound, with bounded degrees covered by Northcott and Kronecker, gives $`\log M(P)\gg_a G(n_*/k)`$. This contradicts the measure bound in (2) at small $c'_a$, since $`n=n_*+O(1)`$. [Dobrowolski's degree-to-measure inequality](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md#a-period-bounded-in-terms-of-the-input-degree)
