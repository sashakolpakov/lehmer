# The largest doubling of repeated ordinary subset sums

Take any odd prime $p$, put $n=\lceil\log_2p\rceil$, and take $x$ of order at least $n$ modulo $p$. Form the ordinary subset sums

~~~math
       A=\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:
                               \epsilon_i\in\{0,1\}\right\}.
~~~

Write $bA$ for $b$ copies added together. Thus $bA$ allows the digits $0,\ldots,b$. Its doubling constant is $K_b=|2bA|/|bA|$.

## A sharp upper bound to prove in the cyclic group

An equivalent problem for uniform exponential growth is to show that for some absolute $\epsilon>0$ and every sufficiently large eligible input,

~~~math
              \boxed{\displaystyle
                 \frac{|nA+nA|}{|nA|}
                     \ \le\ 2^{(1-\epsilon)n/\log_2 n}.}              \tag{1}
~~~

The exponent with $1+o(1)$ in place of $1-\epsilon$ holds unconditionally. The missing constant saving is exactly determined by the infimum $h$ of log Mahler measures of nontorsion algebraic units.

**Theorem.** Let $b=b(n)\to\infty$ be any integers with $L=\ln b=o(n)$. Take the maximum over primes of bit length $n$ and all the indicated multipliers. Then

~~~math
 \boxed{\displaystyle
     \lim_{n\to\infty}\max_{p,x}
          \frac{L}{n\ln 2}\ln K_b
                       =\ln 2-h .}                                    \tag{2}
~~~

The same limit holds if one restricts to order greater than $p^{1/3}$, or deletes any set of primes of density zero, or both. For (1) take $b=n$. The supremum of possible savings, with zero included, is $h/\ln 2$.

There is a general inequality relating the doubling to earlier counts. For **any list of $n$ elements** in the additive group of a prime of bit length $n$, let $A$ denote its subset sums. Then for every integer $1\le m\le b$,

~~~math
  \boxed{\displaystyle
       \ln |mA|+\frac{\ln(b/m)}{\ln2}\ln K_b
                 \le \ln |bA|+O\left(n\frac{\ln L}{L}\right).}          \tag{3}
~~~

The constant is absolute. Thus even without the algebraic interpretation a positive growth rate on the original set forces a saving in (1).

For the list of powers, suppose (2) is attained up to $o(1)$ by some sequence of inputs. Then for every fixed $0<\lambda\le1$,

~~~math
     \frac1n\ln|\lfloor b^\lambda\rfloor A|
                   \longrightarrow h+\lambda(\ln2-h).                \tag{4}
~~~

In particular if uniform growth fails, every sequence approaching the maximum has $\ln|A|=o(n)$, yet $|bA|=p^{1-o(1)}$ and all the intermediate counts in (4) have prescribed rates.

## One lattice for the full doubling

Use the integer kernel $\Lambda$ of the map given by the list. We may assume at least one element is nonzero. Then $\det\Lambda=p$. For the Euclidean covolume in the span write

~~~math
      B_t=\min_{M\subseteq\Lambda}
                   \big(\ln\det M+t(n-\mathop{\mathrm{rank}}M)\big),
                     \qquad \det0=1 .
~~~

Use the greatest-rank minimizer $M$ at

~~~math
            t=L-2\ln L,\qquad s=e^t=b/L^2,\qquad
                       r=n-\mathop{\mathrm{rank}}M .
~~~

All assertions below are for $L$ sufficiently large. We have $r\le(\ln p)/t\ll n/L$. Put $E=\mathop{\mathrm{span}}M$, let $\pi$ be orthogonal projection onto $E^\perp$, and write $\Gamma=\pi\Lambda$. By minimality $M=\Lambda\cap E$. Thus the map from $\mathbb R^n/\Lambda$ onto $E^\perp/\Gamma$ has fibers with intrinsic flat metric isometric to $E/M$ and volume $\det M$. We always use Euclidean volume on fundamental domains.

Write $C_w=[-w/2,w/2]^n$ and let $U(w)$ be the volume of the image of $\pi C_w$ modulo $\Gamma$. We use

~~~math
     U(aw)\le a^r U(w)\quad(a\ge1),\qquad
     U(w)\le w^r\binom nr^{1/2}.                                      \tag{5}
~~~

For the first bound, take a fundamental domain of closest representatives in the norm with ball $\pi C_1$, choosing the lexicographically first vector at ties. It is star-shaped at zero. Indeed a better translate of a contracted vector, including an earlier tie, gives a better translate of the original by the triangle inequality. Intersect this domain with $\pi C_{aw}$ and contract by $1/a$. The second bound follows by summing absolute maximal minors for the [volume of the projected cube](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) and using Cauchy–Schwarz, since their squares sum to one. For $r=0$ take $U(w)=1$ for $w>0$.

The volume of the image of $C_{m+1}$ modulo $\Lambda$ is exactly $|mA|$. Translate to the positive cube and use its partition into unit cells, whose images are disjoint up to boundaries or equal according to their integer classes. Thus

~~~math
       |mA|\le(\det M) U(m+1).                                         \tag{6}
~~~

The point of the next argument is to match the fiber factor in (6) to within $\exp(o(n/L))$ even if $b$ tends to infinity arbitrarily slowly.

## A small exceptional set of coordinates in each fiber

We need the two lower bounds

~~~math
 \begin{aligned}
    \ln |bA|&\ge\ln\det M+\ln U\big(b(1-1/L)\big)-O(n/L^3),
    \\ \ln |bA|&\ge B_t-O(n/L^3).
 \end{aligned}                                                         \tag{7}
~~~

Every sublattice of $`s M^*`$ has determinant at least one, with the dual taken in $E$. In fact optimality bounds the determinant of each rank-$`j`$ orthogonal quotient of $M$ by $s^j$. Duality gives the claim for primitive sublattices and then for all sublattices. Apply [Letwin, Reis and Rothvoss, Theorem 1.1 and Lemma 2.1(iii)](https://arxiv.org/pdf/2610.29238#page=3) to $M/s$ in $E$ and scale back. We get a random vector $X$ uniform modulo $M$ and satisfying

~~~math
           \Pr(|X_i|>z)\le2\exp(-c z^2/s^2)
                          \quad(z>0)
~~~

in each ambient coordinate, with $c>0$ absolute. This includes $E=0$ by taking the zero vector.

Set $u=b/(4L)$. Choose an integer error vector $Z$ coordinatewise with the sign of $X_i$ and magnitude $\lfloor(|X_i|-u)_+\rfloor$. Then

~~~math
   \|X-Z\|_\infty\le u+1,\qquad
   \mathbb E\|Z\|_1\le C n s e^{-c' L^2}
~~~

by integrating the tails. Thus $`\|Z\|_1\le n b^{-4}`$ except with probability $O(b^{-4})$, by Markov for large $L$. There are at most $\exp(O(n b^{-4}L))$ possible retained errors. For $l=\lfloor n b^{-4}\rfloor\ge1$ use $2^l\binom{n+l}l$ by distributing at most $l$ units and choosing signs, and otherwise the only choice is zero.

Take any base point counted by $U(b(1-1/L))$ and a lift $v\in C_{b(1-1/L)}$. The class of $v+X$ is uniform on the fiber, and $v+X-Z$ belongs to $C_{b+1}$. Thus the union of the retained translates $C_{b+1}+Z$ modulo $\Lambda$ covers at least a fraction $1-O(b^{-4})$ in every such fiber. Integrating and applying the unit-cell identity proves the first line of (7).

For the second line use the [distribution before rounding in (4)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#a-probability-distribution-on-a-finite-quotient) on the full space at parameter $t$. Its density modulo $\Lambda$ is at most $e^{-B_t}$, and the strong log concavity there is that of its lift to $\mathbb R^n$, with parameter $2\pi/(\mathrm e s^2)$. Hence it satisfies the same coordinate tail bound before taking residues. The same retained translates of $C_{b+1}$ have probability at least $1-O(b^{-4})$. Bounding that probability by the density times the sum of their volumes proves the second line. This line works at any sufficiently large cap, with the corresponding parameter.

## Comparing the two caps and all earlier ones

From (5), (6) and the first line of (7),

~~~math
 \ln K_b\le r\ln\frac{2b+1}{b(1-1/L)}+O(n/L^3)
                    \le r\ln2+O(n/L^2).                              \tag{8}
~~~

For $m\le b$ the second line of (7) gives

~~~math
       \ln|mA|\le \ln |bA|-r\ln(b/m)+
          O\big(n/L^3+r\ln L+\ln\binom nr\big).
~~~

The error is $O(n(\ln L)/L)$ by $r\ll n/L$. Substitution of (8) proves (3).

For the list of powers return to the proof of [the degree bound (6)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#charging-the-degree-at-the-same-prime). If $r>0$ then $B_t<\ln p$ since the full lattice cannot tie a greatest-rank minimizer of smaller rank. We also have $B_t<nt/2$. That proof gives a marked factor with $h_P<t/2$ and $j\ge r$, by nonincrease of the codimension from the equal pair to the final width. For a cyclotomic factor use $h_P=(\ln2)/3$. Otherwise $h_P=\ln M(P)$, and $h_P<(\ln p)/n$ follows from $B_t<\ln p$ and $t>2(\ln p)/n$. Hence in the latter case the factor is a unit polynomial after normalization. Both cases give $h_P\ge h$, since $h<(\ln2)/3$. We conclude

~~~math
              \ln p\ge B_t\ge nh+r(t-2h),                             \tag{9}
~~~

using $n-2j>0$. This also holds for $r=0$ for large $n$. Combining (8) and (9) proves the upper bound in (2) with additive error $O((\ln L)/L)$.

Suppose the left side for a sequence of inputs tends to $\ln2-h$. Then $rL/n\to\ln2-h$ and $B_t/n\to\ln2$. For $m=\lfloor b^\lambda\rfloor$ with $0<\lambda\le1$ fixed use the second line of (7) at $m$. The corresponding parameter is $\lambda t+o(t)$. The function $B$ is concave as a minimum of affine functions, and at $t_0=(\ln2)/3$ we have $B_{t_0}\ge nh$ by the [least slope bound (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition). Interpolate between $t_0$ and $t$ to get the lower bound in (4). The upper bound follows from (3) and $|bA|\le p$. At $m=1$, (3) gives $\ln|A|\le nh+o(n)$.

## Attaining the bound with growing degree

Fix any nontorsion unit $\beta$ of degree $d$ and log measure $H<\ln2$. Choose $0<\delta<\ln2-H$. By the prime number theorem we can choose primes

~~~math
                 q\sim\frac{(\ln2-H-\delta)n}{d L}.
~~~

Then $q\to\infty$ and $q=o(n)$. Put $\gamma^q=\beta$. As in the [growing radical construction](../2026-12-13/when-repeated-binary-words-fill-a-prime-cycle-at-growing-radical-degree.md#ordinary-binary-growth-without-nontrivial-peaks), the minimal polynomial of $\gamma$ is $P(T^q)$ for the minimal polynomial $P$ of $\beta$, once $q$ is large. Indeed a fixed nontorsion unit is not a $q$-th power in the finitely generated unit group of its field for large primes $q$. Taking the norm of $\gamma$ to that field shows that its relative degree is divisible by $q$. Thus the degree is $d q$ and the log measure is $H$.

For the first $n$ powers at $\gamma$, the number of values of signed words with digits between $-2b$ and $2b$ has logarithm at most

~~~math
       nH+dq\ln b+O_\beta(q\ln(2+n/q))
                    =(\ln2-\delta+o(1))n .                            \tag{10}
~~~

In fact separate the exponents modulo $q$. A class of length $l$ gives a fixed power times a word of length $l$ at $\beta$. The [embedding count (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) at radius $2bl$ gives at most $\exp(lH+d\ln(6bl))$ values. Use $l\le 1+n/q$ and $n/q\asymp_{\beta,\delta} L$.

Take one word for each nonzero value counted in (10). Its nonzero integral norm at $\gamma$ has log absolute value at most $nH+dq\ln(2bn)=O(n\ln n)$ by the embedding bounds. Thus only $\exp((\ln2-\delta+o(1))n)$ primes in the bit interval need to be excluded to ensure that **all** the nonzero values stay nonzero at reduction. In particular the entire partition of the digit words with digits $0,\ldots,2b$ is preserved.

A positive proportion of primes in each sufficiently large bit interval still admit a reduction of $\gamma$ of order greater than $p^{1/3}$. Use the [prime selection in the radical construction](../2026-12-13/when-repeated-binary-words-fill-a-prime-cycle-at-growing-radical-degree.md#ordinary-binary-growth-without-nontrivial-peaks). Start with primes splitting completely in the fixed normal closure of the field of $\beta$. Discard primes dividing norms of $\beta^i-1$ through $i\le 2^{n/3}$ and primes with $q\mid p-1$. The first set has size $O_\beta(2^{2n/3})$ by summing log norms. The second has relative proportion $O(1/q)$ by Brun–Titchmarsh since $q\ll n$. The $q$-th root of the reduction of $\beta$ now exists in the field and has the same order. The exclusions in (10) and any set of primes of density zero still leave a positive proportion.

At the algebraic unit the integer kernel on $n$ sites has rank $n-dq$ since $dq<n$ eventually. For any rank-$`(n-D)`$ integer kernel, let $W(a)$ be the volume of the image of $C_a$ modulo that kernel. Then

~~~math
                  W(ca)\ge c^D W(a)\qquad(c\ge1).                    \tag{11}
~~~

To see this, integrate over the $D$ coordinates orthogonal to the span of the kernel. Above each point in these coordinates, the corresponding section of the dilated cube above the dilated point is the old section scaled by $c$. Its volume after reduction in the kernel span cannot decrease. Translate the section by one of its points before scaling. This leaves the two volumes unchanged by translation invariance, and convexity then gives inclusion. The free coordinates supply the factor $c^D$.

The unit-cell identity for $W$ holds for integer kernels of any rank. Thus at the primes retained above, (11) gives

~~~math
       \ln K_b\ge dq\ln\frac{2b+1}{b+1},\qquad
       \liminf_{n\to\infty}\max_{p,x}
                \frac{L\ln K_b}{n\ln2}\ge\ln2-H-\delta .
~~~

Send $\delta$ down to zero and take the infimum over the fixed units. This proves (2). The [criterion for uniform binary growth](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) now proves the assertion about (1).

## The doubling at every intermediate cap

For an arbitrary list in the prime group put $r(v)=B'_+(v)$, the codimension of the greatest-rank minimizer at $v$. For all sufficiently large $L$,

~~~math
  \boxed{\displaystyle
      r(L+2\ln L)-O(n/L^2)
        \le \log_2 K_b
        \le r(L-2\ln L)+O(n/L^2).}                                    \tag{12}
~~~

The upper bound is (8). For the lower bound use the greatest-rank minimizer $M$ at $v=L+2\ln L$ and define $E,\pi,\Gamma$ as before. Every rank-$`j`$ sublattice of $\Gamma$ has determinant at least $e^{jv}$. Lift its basis to $\Lambda$, adjoin it to $M$ and compare costs at $v$.

Count first modulo $M$ alone, with volume $W$ as in (11). Passing to the quotient by $\Lambda$ identifies at most $\exp(O(n/L^2))$ points of the image of $C_{2b+1}$ over any one point. Indeed, fixing one representative of that point in $\mathbb R^n$, distinct lifts modulo $M$ project to distinct elements of a translate of $\Gamma$ since $M=\Lambda\cap E$. After division by $e^v$ they have Euclidean norm at most $2\sqrt n/L^2$. For any shift $y$ the [stable Gaussian estimate (4)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) gives

~~~math
    \sum_{z\in e^{-v}\Gamma+y} e^{-\pi L^2\|z\|_2^2}
      \le (1-e^{-L^2/(2\mathrm e)})^{-r(v)} .
~~~

Each point counted contributes at least $\exp(-4\pi n/L^2)$. This proves the multiplicity estimate, including in dimension zero. Hence

~~~math
    K_b\ge e^{-O(n/L^2)}\frac{W(2b+1)}{W(b+1)}
         \ge e^{-O(n/L^2)}
                    \left(\frac{2b+1}{b+1}\right)^{r(v)} .
~~~

Taking logarithms proves (12).

Now suppose the list consists of powers and the input sequence attains (2) up to $o(1)$. The individual doubling constants then satisfy

~~~math
 \boxed{\displaystyle
    \frac{L}{n}\log_2 K_{\lfloor b^\lambda\rfloor}
       \longrightarrow
           \begin{cases}
              \ln2-h,& 0<\lambda\le1,
              \\ 0,&\lambda>1 .
           \end{cases}}                                                \tag{13}
~~~

The convergence is uniform on compact subsets of either open interval. At $\lambda=1$ the claim is the hypothesis.

Indeed $r$ is nonincreasing and $B_v$ eventually equals $\ln p$. At $t=L-2\ln L$ we proved $r(t)L/n\to\ln2-h$ and $B_t/n\to\ln2$. With $t_0=(\ln2)/3$ and $B_{t_0}\ge nh$ this forces

~~~math
   \int_{t_0}^t(r(v)-r(t))\,dv=o(n),\qquad
   \int_t^\infty r(v)\,dv=o(n).
~~~

In the first integral the integrand is nonnegative and nonincreasing. For $v/L$ in a compact subset of $(0,1)$, bound $r(v)-r(t)$ by the integral divided by $v-t_0$. Above the transition use the second integral divided by $v-t$. Substituting into (12) at the new cap proves (13).

There is a precise description of the scales involved. Write $\tau_i$ for the **logarithms** of the filtration scales, repeated by dimension. Equivalently $`r(v)=\#\{i:\tau_i>v\}`$ for $v\ge0$, with zeros added for any missing dimensions. The identity $B_0=0$ follows from integrality. Thus $\sum_i\tau_i=\ln p$ and the probability measures satisfy

~~~math
       \frac{1}{\ln p}\sum_i \tau_i\,\delta_{\tau_i/L}
        \ \Longrightarrow
        \ \frac{h}{\ln2}\,\delta_0+
            \left(1-\frac{h}{\ln2}\right)\delta_1 .                    \tag{14}
~~~

Here $\delta_y$ is unit mass at $y$. The scales above $t$ have total log weight $tr(t)+o(n)$, and their total excess over $t$ is the second integral. Those at most $t$ have total excess above $t_0$ equal to the first integral, counting only positive excesses. These two estimates put all but $o(n)$ of the respective weights in arbitrary fixed neighborhoods of one and zero after rescaling. This proves (14).
