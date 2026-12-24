# High moments of reciprocals of ordinary sums

## The count and its main term

Take an $n$-bit prime $p$, a multiplier $x$ of order at least $n$, and write

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad B=A\setminus\{0\},\qquad
 N=|B|,\quad S=\ln|A|,\quad s=S/n .
~~~

Use [retained near-minimizers of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate). In particular there is a nontorsion algebraic unit $\alpha$ reducing to $x$ with degree $d$, log Mahler measure $H$ and

~~~math
         nH\sim S,\qquad d\ln n=o(S),\qquad
         T=nH+d\ln n\sim S=o(\ln p).
~~~

The results below only require these properties of a lift with $d\to\infty$.

For $k\ge2$ and $`a_i\in\mathbb F_p^\times`$ let $R(a)$ count the ordered tuples in $B^k$ with

~~~math
                          \sum_{i=1}^k a_i/y_i=0\bmod p.             \tag{1}
~~~

Use either of the following ranges.

* The coefficients are arbitrary and $`k(k-1)T+d\ln(k!)<\ln p`$.
* There are nonzero integer representatives bounded in modulus by $Q$ with $`(k-1)T+d\ln(kQ)<\ln p`$ and $d\ln Q\le k^2 T$.

In either case

~~~math
          \boxed{\displaystyle
          \ln(1+R(a))\le \frac{kT}{2}
               +O\left(k d\ln(2+T/d)+
                           \frac{kT\ln(2k)}{\ln T}\right).}         \tag{2}
~~~

In particular the count is at most $N^{k/2+o(k)}$ for $\ln k=o(\ln S)$. For the unweighted additive energy of $h$ sums of reciprocals take $h$ plus and $h$ minus signs, $k=2h$. Its exponent $h$ is attained already by identical tuples. This range of orders extends to $`(2h-1)T+d\ln(2h)<\ln p`$.

For the exact main term assume in addition $k\ln(2k)=o(\ln S)$ and $kd\ln n=o(S)$. For each pair put

~~~math
              D_{ij}=\#\{(u,v)\in B^2:a_i/u+a_j/v=0\bmod p\}.
~~~

Uniformly over the coefficients,

~~~math
       \boxed{\displaystyle
         R(a)=\sum_{\mathcal M}\prod_{\{i,j\}\in\mathcal M}D_{ij}
                           +O(N^{(k-1)/2+o(1)}),}                   \tag{3}
~~~

where the sum is over perfect matchings of the $k$ labeled indices, hence zero for odd $k$. For example, on a subset of $B$ containing no opposite pair the $h$-fold additive energy is $h!$ times the $h$-th power of the subset size, with the error in (3). Both bounds hold on any subsets in the respective coordinates with the corresponding changes to the pair counts, retaining $N$ of the full set in the errors.

The [short reciprocal relations](poisson-counts-of-products-at-the-transition.md#a-finite-relation-count) instead sum over the coefficient vectors in a much larger box. The estimates here give a power saving on the non-pairing solutions for each fixed vector. Uniform exponential growth of $N$ remains open.

## A common equation in the number field

Use the same letters for lifted binary sums in $K=\mathbb Q(\alpha)$. The binary partition agrees by the norm bound. For each embedding $\sigma$ put $`W_\sigma=n\max(1,|\sigma\alpha|)^n`$. Each lifted entry is bounded there by $`W_\sigma`$, with $`\sum_\sigma\ln W_\sigma=T`$. Work with ideals of the maximal order $`\mathcal O_K`$. Write $\mathcal N$ for absolute norm on ideals and elements, and $`\nu_{\mathfrak p}`$ for the exponent at a prime ideal.

In the integer coefficient case (1) holds upstairs by multiplying by all denominators. The absolute norm of the resulting expression is at most $`(kQ)^d e^{(k-1)T}<p`$, and if nonzero it would be divisible by $p$. Use the integer representatives as coefficients $`b_i`$ upstairs.

In the arbitrary coefficient case form all solution rows

~~~math
                        \left(\prod_{j\ne i}y_j\right)_{i=1}^k .
~~~

Their rank $r$ modulo $p$ is less than $k$. Every vanishing minor of size at most $k$ vanishes upstairs since its absolute norm is bounded by $`(k!)^d e^{k(k-1)T}<p`$. The rank is therefore the same in $K$. Use a nonzero minor of size $r$ modulo $p$ and Cramer's rule on the corresponding rows. This gives $k-r$ integral kernel vectors, with free coordinates the chosen determinant times the separate coordinate vectors and pivot entries signed minors. Their reductions span the entire kernel. A linear combination of these vectors can be chosen with all $k$ entries nonzero modulo $p$, since the original $a$ belongs to that kernel and has this property. In fact take coefficients in $`\{1,\ldots,k+1\}`$, as each forbidden hyperplane removes at most a $1/(k+1)$ fraction.

In both cases we have common nonzero coefficients $`b_i\in\mathcal O_K`$ satisfying

~~~math
                 \sum_i b_i/y_i=0\quad\text{in }K,\qquad
                  \ln\mathcal N b_i=O(k^2 T).                        \tag{4}
~~~

The size bound follows from the same determinant estimate and $d\ln(k+1)=O(k^2T)$. For (3) we restrict at first to tuples with **no pair canceling** in (1). We can maintain noncancellation in (4) by using a list of at most $(2k^2)^k$ coefficient vectors. Indeed for each tuple forbid the additional pair hyperplanes on the reduced kernel. Each is proper by the original coefficients, so the grid $`\{1,\ldots,2k^2\}^{k-r}`$ suffices. For integer coefficients noncancellation is automatic by reduction.

## Bookkeeping for ideals and generators

Write

~~~math
              E=d\ln(2+T/d)+T\ln(2k)/\ln T .
~~~

We give the estimates that allow the degree and the moment order to grow together.

* The number of integral ideals with log norm at most $V\le kT$ is at most $\exp(V+O(kE))$. Indeed sum reciprocal norms to exponent $1+d/(kT)$ and use $`\zeta_K(1+u)\le (1+1/u)^d`$ by the Euler factors.
* For any fixed integral ideal of log norm $O(k^3 T)$, the number of its divisors with log norm at most $T$ is $\exp(O(E))$. For divisors of log norm at most $kT$ the bound is $\exp(O(kE))$.
* Given a fixed ideal of log norm at most $kT$, splitting it into $k$ labeled integral factors each of log norm at most $T$ costs $O(kE)$ in the logarithm.

Here are the details of the last two estimates. There are $M=O(d+T^{3/4})$ prime ideals of norm at most $T^{1/4}$. For $d\ge\sqrt T$ this follows from the [small prime ideal bound (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit), and otherwise count at most $d$ ideals above each rational prime up to $T^{1/4}$. For one ideal of log norm at most $T$ the small prime valuations are nonnegative integers of sum at most $T/\ln 2$, with log number of choices $O(M\ln(2+T/M))=O(E)$ by the binomial bound. With budget $kT$ this is $O(kE)$. Among larger primes a fixed ideal of log norm $O(k^3T)$ contains $O(k^3 T/\ln T)$ occurrences with multiplicity, and a divisor of log norm at most $T$ uses $O(T/\ln T)$ occurrences. Choosing this many costs $O(T\ln(2k)/\ln T)$ in logarithms by the binomial bound. With budget $kT$ the same argument costs $O(kT\ln(2k)/\ln T)$. For the splitting estimate label the at most $4kT/\ln T$ larger occurrences independently.

For each endpoint $y$ record the nonnegative integers

~~~math
                       \left\lfloor\ln(W_\sigma/|\sigma y|)\right\rfloor .
~~~

Their sum is at most $T$, as $\mathcal N y\ge1$. This costs $O(d\ln(2+T/d))$ in the logarithm. For a fixed principal ideal and such a record, the ratios to one candidate are units with all embedding moduli at most $\mathrm e$. Hence there are at most $(1+2\mathrm e)^d$ candidates by packing in the maximum norm, using that a nonzero integral difference has absolute norm at least one. Likewise the fractional ideal of a ratio $`y_i/y_j`$ and both records leave at most $(1+2\mathrm e^2)^d$ possible ratios.

## Recording the common prime factors only once

Call a prime ideal exceptional if it divides $`\prod_i(b_i)`$. The parts of all $`(y_i)`$ supported on these primes can be specified at cost $O(kE)$ in logarithms. For small primes record the valuations directly as above. The number of distinct larger exceptional primes is $O(k^3 T/\ln T)$ by (4). On each endpoint specify a multiset of at most $4T/\ln T$ such primes, at cost $O(E)$ by the binomial bound with repetitions.

For every remaining prime ideal $\mathfrak p$ put $`v_i=\nu_{\mathfrak p}(y_i)`$. If $`\max_i v_i>0`$ this maximum occurs at least twice, by (4) and the ultrametric inequality. For each $`1\le j\le\max_i v_i`$ form one occurrence of $\mathfrak p$ with support

~~~math
                         \{i:v_i\ge j\}.
~~~

Every support has at least two indices. The sum of log norms of occurrences, each weighted by its support size, is at most $kT$.

Record the product of the occurrences, counting each once regardless of the size of its support. Its log norm is at most $kT/2$. Given this product, the parts it contributes to all endpoint ideals can be recovered at an additional cost $O(kE)$ in logarithms. For small primes simply give each endpoint's valuation in the recorded layers. For larger primes the number of incidences of indices in all the supports is at most $4kT/\ln T$. For each occurrence list its indices followed by a separator. These strings over $k+1$ symbols have length $O(kT/\ln T)$ in total. This encoding works also if we record only some occurrences.

The ideal count and the generator estimates now give (2). The gain of a factor two in the exponent uses the sharing of prime factors across denominators.

## Omitting a matching when no two terms cancel

Suppose $k\ge3$ and there are no canceling pairs. Choose the common equation from the list after (4) so that no two terms cancel upstairs. Let $`P_2`$ be the log norm sum over occurrences supported on exactly two indices, and $`P_3`$ the sum over those supported on at least three. Thus

~~~math
                         2P_2+3P_3\le kT .
~~~

A uniformly random matching of $\lfloor k/2\rfloor$ disjoint pairs includes each edge with probability $\rho=1/(k-1)$ for even $k$, and $1/k$ for odd $k$. Choose a matching covering at least $`\rho P_2`$ of the log norm sum on pair supports. Record its indices but omit **all** occurrences whose support is a matched pair. The product still to be recorded has log norm at most

~~~math
      (1-\rho)P_2+P_3\le \tfrac12(1-\rho)kT\le(k-1)T/2,              \tag{5}
~~~

since $\rho\le1/3$. The list of possible coefficient vectors and the matching cost $O(k\ln(2k))$ in logarithms.

For each matched pair $i,j$ its missing ideal $U$ is a common factor of $`(y_i)`$ and $`(y_j)`$, and these endpoints have no other omitted factors. The fractional ideal of $`y_i/y_j`$ is therefore known. Give the embedding records and specify the actual ratio $`z=y_i/y_j`$ at the cost above. We claim that $U$ is a divisor of a fixed nonzero integral ideal of log norm $O(k^2T)$ determined by the data so far.

Indeed if $`\nu_{\mathfrak p}(U)=w>0`$ then $`v_i=v_j`$ exceeds every other valuation by at least $w$. Consequently

~~~math
            b_i+b_j z=-\sum_{l\ne i,j} b_l y_i/y_l
            \quad\Longrightarrow\quad
            \nu_{\mathfrak p}(b_i+b_j z)\ge w .
~~~

Take **any** pair $`y_i^0,y_j^0`$ of lifted nonzero binary readings with ratio $z$, using a fixed ordering. Then $`b_i y_j^0+b_j y_i^0`$ is integral, nonzero by noncancellation, and its principal ideal is divisible by $U$. Its log absolute norm is $O(k^2T)$, using the embedding bounds for the minors in (4) or the integer coefficient bound. Since $\ln\mathcal N U\le T$, specifying $U$ costs $O(E)$ in logarithms. This applies independently to every matched pair.

After choosing the generators we obtain the bound

~~~math
        \#\{\text{solutions with no pair canceling}\}
           \le \exp\big((k-1)T/2+O(kE+k\ln(2k))\big).               \tag{6}
~~~

For even $k$ one can keep the sharper exponent $(1-1/(k-1))kT/2$ in (5).

## The pairing formula

Under $k\ln(2k)=o(\ln S)$ and $kd\ln n=o(S)$ we have $k(T-\ln N)=o(S)$ and $kE=o(S)$. To see the first assertion, the [binary lower bound (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) gives $nH\le S$ and packing gives $S\le T+O(d)$. For retained inputs the stronger estimate

~~~math
      \frac{d\ln n}{S}\ll \frac{s^{1/3}}{\ln(1/s)}
~~~

follows from the [retained degree bound (1)](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds). Thus $k d\ln n=o(S)$ is automatic for fixed $k$ and at retained inputs whenever $k=O(s^{-1/3})$. In particular (6) is at most $N^{(k-1)/2+o(1)}$.

In a tuple not covered by a perfect matching, remove disjoint canceling pairs until no further removal is possible. The remaining tuple has size $l\ge3$ and satisfies the same type of equation. In the arbitrary coefficient case the size test still holds at $l$. In the integer coefficient case one can keep the bound $O(k^2T)$ for the log norms of all coefficients, and use $\ln(2k)$ in the divisor costs throughout. Thus (6) for the remainder, the at most $N$ choices per canceled pair and the $\exp(O(k\ln(2k)))$ possible partial matchings give the error in (3).

If two different perfect matchings are counted at one tuple, their union has at most $k/2-1$ connected components. One entry in each component determines the other entries by the pair equations. Summing the resulting upper bound over ordered pairs of matchings costs $N^{k/2-1+o(1)}$. This proves (3).

For example let $u$ be uniform modulo $p$ and take

~~~math
       Z_i=N^{-1/2}\sum_{y\in B} c_i(y)
                   \exp(2\pi\mathrm i [a_i u/y]_p/p),
                    \qquad |c_i(y)|\le1 ,
~~~

where brackets give integer representatives. The proof of (3), bounding all error terms in absolute value, gives

~~~math
          \mathbb E\prod_i Z_i
           =\sum_{\mathcal M}\prod_{\{i,j\}\in\mathcal M}
               \mathbb E[Z_i Z_j]+O(N^{-1/2+o(1)}).                 \tag{7}
~~~

This uses additive character orthogonality. Conjugate variables are allowed by negating the corresponding frequencies and conjugating the weights. For a fixed finite collection with converging covariances, the real and imaginary parts therefore converge jointly to the corresponding centered Gaussian law by the method of moments.

## Two adjacent pairs for odd orders

For fixed odd $k\ge5$ it is possible to improve the exponent $(k-1)/2$ in (6) to

~~~math
                     \frac k2-\frac{k+1}{2(k-1)}
~~~

in base $N$, up to $o(1)$. Here require that **no nonempty proper subsum** of (1) vanishes. In choosing (4), forbid all these additional hyperplanes by using a grid of side $2^k+1$, at bounded cost for fixed $k$.

Instead of the previous matching choose two adjacent edges $12,23$ after relabeling, with a matching on the other $k-3$ vertices. Averaging by permutations lets us omit at least the fraction $(k+1)/(k(k-1))$ of $`P_2`$, still at most $1/3$. Recover the disjoint matched pairs as before. Their actual entries can now be fixed, with the generator cost already allowed.

For the three remaining coordinates take a reference triple $`y_1^0,y_2^0,y_3^0`$ consistent with the recorded data, including the embedding records. For another such triple write

~~~math
           y_1=y_1^0 u,\qquad y_3=y_3^0 v,\qquad
           y_2=y_2^0 e u v .
~~~

The two omitted ideals occur once each in the middle coordinate and once in their respective outer coordinates. Hence $e$ is a unit. Its embedding moduli are at most $\mathrm e^3$ by the records, giving $\exp(O(d))$ choices. Fix $e$. The equation is now

~~~math
        A_1/u+A_3/v+C/(uv)+D=0,\qquad
        D=\sum_{i=4}^k b_i/y_i\ne0,
~~~

where $`A_1=b_1/y_1^0`$, $`A_3=b_3/y_3^0`$, $`C=b_2/(e y_2^0)`$. In particular

~~~math
                   (D u+A_1)(D v+A_3)=A_1A_3-CD\ne0 .
~~~

Vanishing of either factor would give a vanishing proper subsum. Multiply each factor by $`L=y_1^0 y_2^0 y_3^0\prod_{i=4}^k y_i`$. Both resulting factors are integral because $`u=y_1/y_1^0`$ and $`v=y_3/y_3^0`$. Their product is fixed. Each factor has embedding bounds of total logarithm $`O_k(T)`$ by the bounds on the entries and minors. Hence the fixed product has only $\exp(o(S))$ possible first factors with these bounds. Indeed the divisor estimate applies with budgets increased by fixed factors and the same generator count applies with the enlarged embedding bounds. The first factor determines $u$, and the second determines $v$. This proves the improved exponent by (5) with the new omitted fraction.

## A large subset with unique sums of reciprocals

There exists **one** subset $B'\subseteq B$ with $`\ln|B'|\sim S`$ on which the following holds. Take distinct $`y_1,\ldots,y_k\in B'`$ and integers $`0<|a_i|\le Q`$. Then

~~~math
 \boxed{\displaystyle
       (k-1)T+d\ln(kQ)<\ln p,\quad Q\le N^{1/2}
          \quad\Longrightarrow\quad
                     \sum_{i=1}^k a_i/y_i\ne0\bmod p.}               \tag{8}
~~~

In fact $Q$ may be any integer below $U/2$, where

~~~math
                U=\exp(nH-Cd\ln(2d))=N^{1-o(1)}
~~~

for a sufficiently large absolute constant $C$. In particular the reciprocal set of $B'$ is a $`B_h`$ set, meaning that every sum of $h$ terms determines its multiset of terms, simultaneously whenever $`h<U/2`$ and

~~~math
                         (2h-1)T+d\ln(2h^2)<\ln p .
~~~

Just collect the coefficients of any equality of two sums. The same subset works for every allowed coefficient vector.

To construct $B'$, take degree-one prime ideals of $`\mathcal O_K`$ with distinct rational primes in $(U/2,U]$. There are $\exp((1+o(1))S)$ choices. Here are the parameters in the [degree-one prime count](../2026-12-23/one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes). The field discriminant satisfies $`\ln(|\Delta_K|d^d)=O(d\ln(2d))=o(S)`$ by the Vandermonde bound. Apply [Thorner and Zaman, Corollary 1.2 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) to the identity extension $K/K$ at $U$ and $U/2$. The relative errors tend to zero, and even with an exceptional zero $\beta>1/2$ the main term at $U$ is

~~~math
        \int_\beta^1\frac{U^t}{t}\,dt
           \gg U\min\{1-\beta,1/\ln U\}=U^{1-o(1)} .
~~~

At $U/2$ it is at most $2^{-\beta}$ times as large. The ordinary logarithmic integral gives the same order of lower bound on subtraction in the absence of such a zero. Discard at most $d\sqrt U$ ideals of higher residue degree and divide by $d$.

For each prime ideal $\mathfrak q$ in this list with rational prime $q$, its contraction to $\mathbb Z[\alpha]$ has index $q$ since the integers map onto the residue field. By [ordinary coverage at a prime ideal](../2026-12-23/from-injectivity-to-full-coverage-with-prescribed-binary-digits.md#the-transition-for-a-single-prime), the zero class has at least two distinct binary readings. Indeed $H\to0$, $\ln q\gg d\ln(2d)$ with quotient tending to infinity, and $nH-\ln q\ge C d\ln(2d)$. The assertion even allows the prescribed count $\lfloor n/2\rfloor$. Choose a nonzero reading $`y_{\mathfrak q}`$ in this class. No such reading can belong to any other ideal on the list since $(U/2)^2>e^T$ eventually. Reduction of these readings at the original prime $p$ gives the required subset.

If the sum in (8) vanished, clearing denominators gives an equality upstairs as in (4). Reduce that equality at the prime ideal assigned to $`y_1`$. The term $`a_1\prod_{i\ne1} y_i`$ is nonzero there, and every other term vanishes. This contradiction proves (8).

There is also a version with **binary numerators**. Put

~~~math
              v=n-\left\lceil\frac{d\ln n+Cd\ln(2d)+3}{H}\right\rceil
                           =(1-o(1))n ,
       \qquad A_v=\sum_{j=0}^{v-1}\{0,x^j\}.
~~~

For **every** list of distinct $`y_1,\ldots,y_k`$ in the same $B'$ with $`kT+d\ln k<\ln p`$, the map

~~~math
               (z_1,\ldots,z_k)\longmapsto\sum_i z_i/y_i\bmod p
                    \quad\text{on }A_v^k                             \tag{9}
~~~

is injective. In a collision the cleared relation lifts since its norm is bounded by $`k^d e^{kT}<p`$. Every nonzero difference of two lifted numerators has absolute norm at most $`e^{vH+d\ln n}<U/2`$. Reducing at each assigned prime therefore forces all the differences to vanish. At the largest allowed $k\sim\ln p/S$, (9) gives $p^{1-o(1)}$ distinct outputs because $`\ln|A_v|\ge vH\sim S`$.

[Full coverage by sums with ordinary denominators](full-coverage-by-sums-with-ordinary-denominators.md#the-transition-for-a-prescribed-list) uses slightly shorter denominators and the whole binary word for each numerator.
