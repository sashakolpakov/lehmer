# Simultaneous binary collisions over all subsets of slow multipliers

Let $`n=\lfloor\log_2p\rfloor`$ and fix a sufficiently small positive $`u`$. Let $`E_p`$ consist of all $`x\in\mathbb F_p^\times`$ with $`\mathrm{ord}_p(x^2)>p^{1/3}`$ for which the ordinary width-$`n`$ binary sum has an atom of mass at least $`e^{-un}`$. This includes all such multipliers with at most $`e^{un}`$ distinct sums. Take one difference $`F`$ of two independent fair binary words, evaluating the **same** polynomial at every multiplier. For a nonempty $`A\subseteq E_p`$ put

```math
 b_p(A)=\Pr\{F\ne0,\ F(x)=0\text{ for every }x\in A\},\qquad
 D(n)=\left(\frac{\ln\ln n}{\ln n}\right)^3 .
```

Here $`F\ne0`$ means that the words are different before reduction. Let $`s_n=\lfloor(1/2-3/\ln\ln n)n\rfloor`$ for sufficiently large $`n`$. On writing $`N=\lfloor\log_2 X\rfloor`$ and taking uniform prime means in $`X<p\le2X`$, one has

```math
  \mathbb E_p\sum_{\substack{\varnothing\ne A\subseteq E_p
                   \\ |A|\le s_n}} b_p(A)
       \le \exp[-(9/4-o(1))N D(N)].                                    \tag{1}
```

There is also an estimate covering **all** nonempty subsets, of unbounded size. For a sufficiently large constant $`a`$ depending on the chosen degree and measure bounds below, set $`z_n=2\exp(-a/\ln n)`$. Then

```math
    \mathbb E_p\sum_{\varnothing\ne A\subseteq E_p}
                    (z_n-1)^{|A|} b_p(A)
       \le \exp[-(9/4-o(1))N D(N)].                                    \tag{2}
```

In particular (1) includes every selection of distinct slow multipliers satisfying any specified multiplicative independence condition. The terms for incompatible or identical partitions require no exception. This estimates simultaneous collisions over the entire family; it gives no logarithmic bound on the unweighted number of slow multipliers.

## A catalogue for the product of every factor hit

We only need all the marks on each dyad to be covered by reductions of monic irreducible nontorsion unit polynomials of degree $`O(N)`$ and log Mahler measure at most one. The all-prime atom lift gives this for the fixed sufficiently small $`u`$ above. The height-sensitive census bounds the log size of the entire catalogue by $`O(N/\ln N)`$. The proof below applies to any marked sets with this same coverage, including all scalar roots of every polynomial in that catalogue. [Every-prime lift and height-sensitive catalogue](https://github.com/1337isnot1337/solved-conjectures/blob/b3e0248d9591a89de7f98f73cc4acd76ba0ba5b1/research/lehmer-mahler-measure/counting-polynomials-of-small-log-mahler-measure.md)

Let $`Z_p(F)`$ count marks in $`E_p`$ with $`F(x)=0`$, and set $`Z_p(0)=0`$. The two sums at each prime in (1) and (2) equal the binary-word expectations of $`\sum_{j=1}^{s_n}\binom{Z_p(F)}{j}`$ and $`z_n^{Z_p(F)}-1`$, respectively, by counting subsets. Always $`Z_p(F)<n`$.

For nonzero $`F`$, form the squarefree monic product $`B_F`$ of all catalogue polynomials dividing $`F`$ over the rationals. Write $`d=\deg B_F`$, with $`d=0`$ for the empty product. Except at $`\exp(O(n/\ln n))`$ primes per dyad, **for each fixed** $`F`$, every marked zero of $`F`$ is a zero of $`B_F`$ and $`Z_p(F)\le d`$. Indeed if a catalogue polynomial $`P`$ does not divide $`F`$, its resultant with $`F`$ is a nonzero integer of log absolute value at most $`(\deg P)\ln n+n\ln M(P)`$. It has only $`O(\ln n)`$ prime divisors in the dyad. The exceptional primes can depend on the sampled word. The catalogue, degree bounds and exceptional count can be used separately at the two possible values of $`n`$.

There is a constant $`C`$ such that for each $`\sqrt n\le d<n`$ the number of possible products $`B_F`$ of degree $`d`$ is at most $`\exp(Cd/\ln n)`$. To see this, $`\ln M(B_F)\le\ln M(F)\le(\ln n)/2`$ by Jensen and Parseval. Every nontorsion constituent of degree at most $`O(n)`$ has log measure at least $`(9/4-o(1))D(n)`$ by the asymptotic form of Dobrowolski's bound due to Louboutin. Bounded degrees have a fixed positive minimum by Northcott. There are thus $`O((\ln n)^4)`$ constituents. Recording their ordered degrees costs $`O((\ln n)^5)`$ in the logarithm. For degrees $`d_i\ge n^{1/4}`$ the individual census costs $`O(d_i/\ln n)`$ per constituent; its $`d_i^{11/16}\sqrt{\ln(2d_i)}`$ remainder fits this bound. The smaller degrees cost in total $`O(n^{1/4}(\ln n)^4)=o(d/\ln n)`$. This proves the product count. [Louboutin's lower bound as stated by Langevin, page 53](https://www.imo.universite-paris-saclay.fr/~biblio/numerisation/docs/39_SEMINAIRE/pdf/39_SEMINAIRE.pdf#page=58)

## How probable is divisibility by one product?

For any fixed monic unit polynomial $`B`$ of degree $`d<n`$, divisibility of $`F`$ implies divisibility modulo two. The parity coefficients are independent uniform bits, so $`\Pr(B\mid F)\le2^{-d}`$. Two refinements give additional decay before the degree approaches the width.

Integrate the collision kernel on the character torus of $`\mathbb Z[T]/(B)`$. Each block of $`d`$ consecutive powers is an integral basis since $`T`$ acts invertibly, so the character phases on a block are independent uniform circle variables. Discard trailing factors, which lie in $`[0,1]`$, and use Hölder on $`b=\lfloor n/d\rfloor`$ full blocks. Each one-dimensional integral is $`\int_0^1\cos^{2b}(\pi t)\,dt=4^{-b}\binom{2b}{b}\le(b+1)^{-1/2}`$, by the successive central-binomial ratios. Hence

```math
       \Pr(B\mid F)\le (d/n)^{d/2}.                                     \tag{3}
```

With one full block and $`h=\min(n-d,d)`$ positions in the next block, instead use the conjugate Hölder exponents $`j/(j-1),j`$, for any integer $`j\ge2`$. The first ordinary integral is at most $`1/2`$ because the exponent on $`\cos^2`$ is at least one. On the second block use the same central-binomial bound. This gives

```math
  \Pr(B\mid F)\le 2^{-d}
    \exp\!\left(\frac{d\ln2-(h/2)\ln(j+1)}j\right).                    \tag{4}
```

In particular, when $`d\le(1-4/\ln\ln n)n`$, use $`j=\lceil\sqrt{\ln n}\rceil`$. Then $`h/d\ge4/\ln\ln n`$ for large $`n`$ and (4) is at most $`2^{-d}\exp(-c d/\sqrt{\ln n})`$ for an absolute $`c>0`$.

At small degree we also use the atom bound for a nontorsion irreducible $`P`$ with log measure $`H`$. It gives $`\Pr(P\mid F)\le e^{-n I(H)}`$, since a collision probability is at most the largest binary atom. The increasing function $`I`$ satisfies $`I(H)=H+O(H^2)`$ at zero. All eligible factors therefore have $`I(H)\ge(9/4-o(1))D(n)`$. [Native atom bound](https://github.com/1337isnot1337/solved-conjectures/blob/2e2b2f7b6115b89260263207564c5e4388ceea84/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Summing all subset sizes

Put $`d_0=nD(n)/\sqrt{\ln\ln n}`$. At a nonexceptional prime both generating sums, before the word expectation, are zero when $`d=0`$ and at most $`2^d`$ otherwise. For $`0<d<d_0`$ at least one catalogue factor of degree at most $`d_0`$ divides $`F`$. There are $`\exp(o(nD(n)))`$ such candidates by the census. The preceding atom bound, together with $`2^{d_0}=\exp(o(nD(n)))`$, gives the right side of (1).

For $`d_0\le d\le n/64`$ sum (3) over the possible products and allow all $`2^d`$ subsets. The negative log left after counting is at least $`c d\ln(n/d)`$ for large $`n`$, uniformly on this interval. At its lower end this is already of order $`nD(n)\sqrt{\ln\ln n}`$. The sum of these contributions is $`\exp(-\omega(nD(n)))`$, where the notation means that the negative log divided by $`nD(n)`$ tends to infinity. For $`n/64<d\le(1-4/\ln\ln n)n`$, use (4): the extra $`c d/\sqrt{\ln n}`$ exceeds both $`Cd/\ln n`$ from the catalogue and any constant multiple of $`nD(n)`$.

For the remaining degrees, $`d/2-s_n\ge n/\ln\ln n`$. The binomial lower-tail bound gives $`\sum_{j\le s_n}\binom dj\le 2^d\exp(-c n/(\ln\ln n)^2)`$. The factor $`2^d`$ cancels the parity divisibility bound; the remainder again dominates the catalogue cost. This proves (1) on the nonexceptional incidences. For (2) simply use $`z_n^d 2^{-d}=\exp(-ad/\ln n)`$ and choose $`a>C+1`$.

Finally the exceptional primes for a fixed word have dyadic proportion at most $`X^{-1}\exp(C' n/\ln n)`$. For (1) bound their subset sum by the same binomial lower tail at $`d=n`$. For (2) bound it by $`z_n^n`$, with $`a>C'+1`$ as well. Since $`2^n\le2X`$, both errors are $`\exp(-\omega(nD(n)))`$ after averaging the word. The two widths in the dyad differ by one and have asymptotically equal $`nD(n)`$, which completes both estimates.

## What this implies for one prime and for an unweighted count

By Markov's inequality both bounds with $`n`$ in place of $`N`$ hold on a density-one set of primes. For example multiply the dyadic estimates by $`\exp(\sqrt{N D(N)})`$ and discard that vanishing fraction of primes. On these primes, for any $`v<\ln2`$ fixed, the number of nonempty selections $`|A|\le s_n`$ with at most $`e^{vn}`$ possible **joint** endpoints is at most $`\exp(vn-(9/4-o(1))nD(n))`$ up to an absolute constant. Indeed each has $`b_p(A)\ge e^{-vn}-2^{-n}`$ by Cauchy–Schwarz. This is a count of subsets, not a count with multiplicity from sampling words.

Also take any $`A\subseteq E_p`$ of size $`1\le l\le2s_n`$. At least half of its subsets have size at most $`s_n`$. Every nonempty such subset has collision probability, with identical words removed, at least $`b_p(A)`$. With the singleton case included, there are at least $`2^l/4`$ such nonempty subsets. The number $`K_n(A)`$ of joint binary endpoints therefore satisfies

```math
 K_n(A)\ge
    \left(2^{-n}+4\,2^{-l}\exp[-(9/4-o(1))nD(n)]\right)^{-1}.
```

These conclusions permit large populations of slow individual marks whose joint readout has high entropy.
