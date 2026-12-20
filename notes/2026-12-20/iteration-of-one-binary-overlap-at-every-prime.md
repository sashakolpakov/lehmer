# Iteration of one binary overlap at every prime

A fixed number of extra binary sets suffices to control the shift by its full Mahler exponent. The argument iterates a covering in a polynomial quotient. Keeping the entire quotient in the covering step is useful because it permits a bound at every prime.

## A bound for the original binary set

At an odd prime $p$ of bit length $n$ take an $x$ of order at least $n$. Let $S_j$ be the subset sums of $1,x,\ldots,x^{j-1}$ and put $S=S_n$, $s=|S|$, $K=|S+S|/s$. Write

~~~math
      \rho_m=\max_z\frac{|S\cap(z+x^m S)|}{s},\qquad
      T_m=\frac{\#\{(a,b,c,d)\in S^4:a-b=x^m(c-d)\}}{s^3}.
~~~

The counts are on distinct values. Then $T_m\le\rho_m$ by summing squares of the intersection sizes over $z$, since their sum is $s^2$.

**Theorem.** If $s^{68}\le2^n$ there is a nontorsion unit $\beta$ reducing to $x$, of degree $d$ and log Mahler measure $H$, for which simultaneously

~~~math
  \boxed{\begin{aligned}
       nH+0.38d&\le\ln s,\qquad \ln K\ge d/16,
       \\ K^{-5}\rho_m&\le e^{-d/20} e^{-mH}
                             \qquad(0\le m\le\lfloor n/4\rfloor).
  \end{aligned}}                                                       \tag{1}
~~~

In particular the polynomial with coefficients $K^{-5}T_m$ needs only the original binary sums and their doubles. There is no lower cutoff on the energy and no exceptional set of primes.

## The covering step

Let $C$ be the binary readings at length $n$ in $R=\mathbb Z[X]/(F)$, where $F$ is monic, has constant term $\pm1$ and has a root $\beta$ with $H=\ln M(\beta)\le(\ln2)/68$. Write $L$ for multiplication by $X^m$ in $R$, an automorphism. If $0\le m\le n$, then for any translate,

~~~math
       \boxed{\displaystyle |C\cap(z+LC)|\le |4C|e^{-mH}.}            \tag{2}
~~~

Here $4C$ means addition of four copies. Put $J=C\cap(z+LC)$ and assume it is nonempty. Set $U=C+C-C$. Choose a maximal family of disjoint translates of $J$ by elements of $LU$, with translation set $D$. Then

~~~math
       |D||J|\le |LU+J|\le |U+C|=|4C|,\qquad
       LU\subset D+J-J\subset D+C-C .
~~~

The equality uses that $-C$ is a translate of $C$ by complementing every bit. The first containment follows by maximality. Adding $C$ gives $C+LU\subset D+U$. This is the step that can be repeated with no increase of the set $U$.

Starting at $C\subset U$ and iterating $Y\mapsto C+LY$ shows

~~~math
        |C+LC+\cdots+L^t C|\le |U|\,|D|^t .
~~~

The union of the underlying windows covers every position up to $n+tm-1$. Assigning each position to just one window includes every binary word of length $n+tm$. Evaluating at $\beta$ and using the [binary volume lower bound](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $`e^{(n+tm)H}\le |U|\,|D|^t`$. Let $t$ tend to infinity to conclude $|D|\ge e^{mH}$. This proves (2).

## Choosing a common length for all shifts

Put $u=(\ln2)/68$. Use the largest integer $0\le l\le\lfloor n/4\rfloor$ for which $|S_{n+l}|\le e^{(n+l)u}$. It exists by hypothesis. Set $M=n+l$.

Apply the [projection argument at the one-in-sixty-eight cutoff](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#adjusting-the-projection) at width $M$. We check the width and order conditions explicitly since this width can exceed the bit length. The initial Gaussian calculation at threshold nine uses only the support bound at $M$. It gives initial cost below $0.225M$ and codimension at most $M/40$. The threshold adjustment needs $0.53M<\ln p$. This holds since $n\ge68$ and $0.53(5/4)n<(n-1)\ln2$. All minimizing spans, the cost bounds and the conclusion that $F$ is monic of degree $f\le M/40$ with unit constant term follow unchanged.

Choose an irreducible factor of $F$ vanishing at $x$ modulo $p$ and let $\beta$ be a root. The order condition is used to exclude a cyclotomic factor. Use the initial minimizing lattice **at width $n$**. Its cost is at most $0.225n$ and rank at least $0.975n$ by the support hypothesis at $n$. Its zero padding lies in the initial minimizer at $M$ by nesting. To see the nesting directly, for primitive sublattices $A,B$ of the common modular kernel use the submodularity of log covolume

~~~math
          \ln\det(A+B)+\ln\det(A\cap B)
                            \le\ln\det A+\ln\det B .
~~~

Both minimizers are primitive in their kernels, since enlargement at the same rank decreases covolume. The shorter kernel is primitive in the longer one by padding. The inequality follows by completing a basis of the intersection on each side and bounding the volume of the combined projected columns by the product of their two volumes. For the two minimizers the intersection is available at $n$ and the sum at $M$. The rank terms cancel, so the sum is also minimizing at $M$ and greatest rank and saturation give the assertion. All initial rows are therefore divisible by the chosen factor by the same nesting through the threshold adjustment. If $\beta$ were torsion, its order would be at least $n$ by reduction. The [cycle determinant bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would force log covolume at least $0.975n(\ln2)/3>0.225n$ for the width $n$ lattice. Thus $\beta$ is nontorsion.

Write $t\ge9$ for the final threshold, and $\delta=Mt e^{-2t}\le f/20000$. By the [fiber count (6)](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#reduction-of-pairs-of-sums), a single residue contains at most

~~~math
                     \exp((\pi\mathrm e j^2+2/9)\delta)              \tag{3}
~~~

different remainders from words in $[0,j]^M$. The same estimate holds for any translate of this digit box. Indeed after subtracting the center and applying the scaled projection, the radius in the proof there is $(j/2)\sqrt M e^{-t}$, also for $j=4$. We use exponents $9\delta,35\delta,137\delta$ for $j=1,2,4$.

The [last step of the cutoff proof](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows) at width $M$ gives $H\le u$. The same overlapping-window estimate in $R$ at width $n$ gives

~~~math
          (n-f)H+f\ln(3/2)\le\ln|C|\le\ln s+9\delta .
~~~

Thus $nH+0.38 f\le\ln s$. The [additive energy proof](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#reduction-of-pairs-of-sums) uses only the bounds in (3) for $C,2C$ and the full cube on the first $f$ positions of $C$. Hence the normalized additive energy is at most $(7/8)^{f/2}e^{62\delta}\le e^{-f/16}$. It is at least $1/K$ by Cauchy–Schwarz, so $\ln K\ge f/16$.

## Transferring a translated overlap

For $m\le l$ select a maximizing translate in $\rho_m$ and lift each of the $s\rho_m$ pairs to a pair $a,b\in C$. All $a-X^mb$ have the same residue, and are represented by digits from $[-1,1]$ through length $M$. By (3) they take at most $e^{35\delta}$ values in $R$. Each value gives at most $|4C|e^{-mH}$ pairs by (2), since $X$ is a unit. Again by (3),

~~~math
        s\rho_m\le e^{35\delta}|4C|e^{-mH}
                       \le e^{172\delta}|4S|e^{-mH}.                 \tag{4}
~~~

Here $|4S|\le K^4s$. For completeness choose a nonempty $Y\subseteq S$ minimizing $\lambda=|Y+S|/|Y|\le K$. For any finite $D$ enumerate the translates of $Y$ indexed by $D$. In a new translate let $Y'$ be the part of $Y$ already covered after translation. Upon adding $S$, the new part contributes at most $|Y+S|-|Y'+S|\le\lambda(|Y|-|Y'|)$. Summing gives $|Y+D+S|\le\lambda|Y+D|$. Iteration proves the stated bound. Thus $K^{-5}\rho_m\le e^{172\delta-f/16}e^{-mH}\le e^{-d/20}e^{-mH}$.

For $m>l$ in the required range the support at length $n+m$ exceeds $e^{(n+m)u}$. Put $I=S\cap(z+x^m S)$ for a maximizing $z$. Then

~~~math
        e^{(n+m)u}< |S_{n+m}|\le|S+x^m S|
          \le\frac{|S+I|\,|x^m S-I|}{|I|}\le K^2s/\rho_m .
~~~

For the third inequality choose one representation of each sum and insert an element of $I$ with opposite signs in its two entries. This is injective because the sum recovers its chosen representation. The last inequality uses that $-S$ is a translate of $S$. Since $s\le e^{nu}$ and $H\le u$, we obtain $K^{-5}\rho_m\le K^{-3}e^{-mH}$, which suffices for (1).

## One count for the Tauberian test

Define for $0\le m\le\lfloor n/4\rfloor$,

~~~math
      b_{n,m}=e^{-um}+
       \mathbb E_p\sum_{\substack{\mathop{\rm ord}_p(x)\ge n\\s^{68}\le2^n}}
                                   K^{-5} T_m,
       \qquad D_{n,k}=\sum_{m\ge k}\binom mk b_{n,m} ,                 \tag{5}
~~~

using zero coefficients past the indicated cutoff. The expectation is the uniform mean over the $n$-bit primes. With $h$ the infimum of positive log Mahler measures of units and $h_0=\min(h,u)$,

~~~math
       \boxed{\displaystyle
           \lim_{n\to\infty}\frac{D_{n,k+1}}{D_{n,k}}
             =\lim_{n\to\infty}D_{n,k}^{1/k}
             =\frac1{e^{h_0}-1}
                    \quad(k\to\infty,\ k=o(n)).}                     \tag{6}
~~~

Both limits are positive infinity for $h_0=0$. The same holds if $T_m$ in (5) is replaced by $\rho_m$ or by $|S\cap x^m S|/s$.

Indeed the [candidate count (4)](the-total-contribution-of-large-degrees-to-binary-collisions.md#counting-the-candidate-degrees) costs $O(e^{0.0052d})$ per degree, so (1) bounds the total contribution of degrees at least $D$ at each prime by $O(e^{-0.044D}e^{-mh_0})$. This gives the upper bound in [the derivative argument (14)](the-resolvent-of-two-repeated-subset-sums.md#the-derivative-ratio-at-growing-order), as well as the bound (13) there by splitting at $d=m$.

For the lower bound fix one unit with $H<u$. Every reduction is eligible at all large widths and the average number of roots tends to one as in [the prime average proof](the-resolvent-of-two-repeated-subset-sums.md#passing-to-the-prime-average). With $b$ neutral conjugates the fixed-unit bounds give $s\asymp_\beta e^{nH} n^b$ and $K\ll_\beta1$. The set $S+x^m S$ is contained in $2S_{n+m}$, of size $O_\beta(e^{(n+m)H} n^b)$ by the embedding bound before reduction. Cauchy–Schwarz on its representation counts gives $T_m\ge s/|S+x^m S|\gg_\beta e^{-mH}$. The untranslated intersection contains $x^m S_{n-m}$ and so has relative size $\gg_\beta e^{-mH}$ as well. These estimates are uniform through $n/4$. Together with the reference term this proves (14) of the linked argument, establishing (6).

In particular the original four-variable count in (5) has a fixed power of the doubling ratio as weight, independent of the bit length. The remaining estimate would be boundedness of the derivative ratio along even one sequence of the indicated orders. The proof permits divergence and leaves that estimate open.
