# A Tauberian test at the information threshold of an ordinary random mask

A sharp random-mask profile to relative error $o(1)$ leaves open the rate at which the corner moves as the width grows. Here is an exact test for positive growth using **one mask density per width**. At that density count how much uncertainty in the sum on the first half remains after the total and both masks are given. If positive growth fails, even typical masks must admit many different first-half sums for a common total at infinitely many widths.

## A finite experiment

Set $L=\ln 2$. For each large integer $n$, use primes of bit length $4n^2$ and multipliers $x$ of order at least $4n^2$. For a width $k$ keep each position in $[0,k)$ independently with probability $u$. On the resulting mask $I$ use independent fair bits. Write

~~~math
 h_k(u)=\mathsf H\left(\sum_{i\in I} B_i x^i\ \middle|\ I\right),
 \qquad b_k(u)=h_k(u)/k,\qquad
 A_n(u)=\frac1n\sum_{k=n}^{2n-1} b_k(u),\qquad
 \phi(u)=\frac L{10}(u+u^2).
~~~

At each pair maximize $A_n(u)-\phi(u)$ on the grid $u=j/n^3$, $0\le j\le n^3$. Choose a pair **minimizing** this maximum, and take a maximizing grid point $u_n$ there. Write $V_n$ for the value. Break ties arbitrarily. All comparisons reduce to integer comparisons, since each value is a rational linear combination of logarithms of integers.

At the chosen pair and density take independent masks $I,J$ on $[0,n)$ and independent fair sums $X,Y$ on them. Compute

~~~math
      T_n=\mathsf H(X\mid X+x^nY,I,J)
          =2h_n(u_n)-h_{2n}(u_n).
~~~

Indeed, given the total and $X$, the second sum is determined. Only the ambiguity in the **reading** of the first half counts. Different words with the same first-half reading do not contribute to this conditional entropy.

**Theorem.** There is an absolute $\delta>0$ giving at least $e^{\delta m}$ ordinary binary sums on the first $m=\lceil\log_2 p\rceil$ powers at every sufficiently large prime $p$ and every multiplier of order at least $m$ if and only if

~~~math
                   \boxed{\displaystyle
                      \sum_{n\ge n_0}\frac{T_n}{n^2 u_n}<\infty.}      \tag{1}
~~~

Equivalently the series with an extra factor $z^n$ stays bounded as $z\uparrow1$. The partial sums in (1) are unconditionally $O(\ln\ln N)$ through $N$. In case of failure,

~~~math
   u_n\to0,\qquad
   \limsup_{n\to\infty}
      \frac{(\ln n)^4}{(\ln\ln n)^3}\frac{T_n}{n}>0.                    \tag{2}
~~~

In particular an upper bound $T_n=O(n/(\ln n)^4)$ suffices for uniform exponential growth.

The density has a direct interpretation. Choose the width uniformly from $n,\ldots,2n-1$, then one uniform distinguished site. Always retain this site. The mean mutual information of its bit with the sum, given the width, site and mask, equals

~~~math
                    (1+2u_n)L/10+O(n^{-2})                           \tag{3}
~~~

in the failure regime. Thus the test follows a fixed information level. We give a more precise link to sharp profiles below.

## What fixes the scale

Work first with a single pair, or with powers of a nontorsion algebraic unit. Write $d$ for the largest size of a subset of the first $n$ sites having all its binary sums distinct, and put $\rho=d/n$. For $n\le k\le2n$ we have

~~~math
      Lu-2u^2/\rho\ \le\ b_k(u)
         \ \le 2\rho(1+\ln(1+u/\rho)),\qquad b_k(u)\le Lu.             \tag{4}
~~~

For the lower bound, at a fixed mask the collision probability equals $2^{-|I|}$ times the sum of $2^{-|v|}$ over all signed returns on that mask, including zero. Taking the mean of the latter sum gives the signed return partition at activity $u/2$ on all $k$ sites. Its log is at most $u^2 k(2k-1)/(2d)$ by the [translated dissociated estimate](what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations). Indeed, for the character angles $y_i$, bound the product of $1+u\cos y_i$ by the exponential of the sum of the linear parts. Cover the sites by the intersections with all $2k-1$ translates of a dissociated set of size $d$. Each site is covered exactly $d$ times. Apply Hölder with equal exponents and use $e^{t\cos y}\le\cosh t+\sinh t\cos y$ on each translate, with $t=(2k-1)u/d$. All nonconstant terms integrate to zero, and $\ln\cosh t\le t^2/2$. Shannon entropy dominates negative log collision probability, and Jensen gives the lower bound in (4).

For the upper bound, each dissociated set in the longer interval has size at most $2d$ by splitting at $n$. The [binary Sauer bound](what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) gives at most $\sum_{j\le 2d}\binom mj$ outputs on a mask of size $m$. This is at most $e^{2d}(1+m/(2d))^{2d}$ by bounding the sum by $t^{-2d}(1+t)^m$ at $t=2d/(m+2d)$. Average the log by Jensen.

Let $v$ be the maximum of $A_n-\phi$ at this pair, either on the grid or on $[0,1]$, and $u$ any maximizing density. Then with absolute constants

~~~math
                        v\asymp u\asymp \rho .                         \tag{5}
~~~

Indeed $u=L\rho/8$ in (4) gives $v\gg\rho$. Rounding to the grid costs $O(n^{-3})$ by the one-bit bound and $\rho\ge1/n$. Also $v\le Lu$, and positivity requires $Lu/10\le2\rho(1+\ln(1+u/\rho))$, giving $u=O(\rho)$.

For later use, $h_k(u)$ is concave in $u$ and $0\le b_k'(u)\le L$. Differentiate the mask expectation. The summand for a site is its expected gain when inserted, the information about that bit when present. Adding other bits decreases this by data processing. Each mixed second derivative for two different site probabilities belongs to $[-L,0]$, and the pure second derivatives vanish by separate affinity. Hence $|b_k''|\le kL$. This proves (3) by comparison with the two adjacent grid points whenever the optimizer is interior.

## Consistent choices across widths

Write $\bar V_n$ for the minimum over all nontorsion units of the maximum over continuous $u\in[0,1]$. The minimum exists since the binary partitions at width $2n$ have only finitely many possibilities. We use

~~~math
          |V_n-\bar V_n|\ll n^{-3},\qquad
          \bar V_n\gg (\ln\ln n/\ln n)^3 .                           \tag{6}
~~~

Here are details of the transfer. At the degree-ten benchmark the full entropy per bit is less than $0.17$ eventually by the [embedding count](an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs). The same upper bound applies to every masked rate there since independent addition increases entropy. At any native minimizer, at $u=1$ the mean of the full rates is therefore at most $0.17+L/5<0.34$. This forces a binary collision through width $2n$ and log measure $H<0.4$ by the [Gaussian lower bound (7)](an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs), using the trivial rate $L$ below the degree. Thus the degree is below $2n$.

At width $2n$ the [finite reduction](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) now applies. Its prime estimate supplies an eligible reducing root in this bit interval. Reduction cannot increase any of the masked entropies. Conversely the modular minimizer must also have a binary collision by the benchmark. As in the linked proof, a nontorsion irreducible unit factor of its signed difference reduces to the multiplier. The norm bound preserves the entire labeled partition at width $2n$, and therefore at every shorter width and on every mask. This gives the same minimum on the grid in both settings. The mesh estimate proves the first part of (6). At a native minimizer the [sparse dissociated bound](what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) gives $\rho\gg H_n$, where $H_n$ is the least positive log measure up to degree $n$. For clarity, if the degree is at least $n$, $\rho=1$. Otherwise apply the [native estimate (7)](what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure) with $h=\min(H_n,1/K)$ and $u=Kh$ for a sufficiently large absolute $K$. The mean negative log peak per site is at least $h/2$ by Jensen. Formula (4) then forces $\rho\gg h$. Now (5) and [Dobrowolski's lower bound](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) give (6).

For each fixed density, $h_k$ is concave in the width. Its increment equals $u$ times the information in the sum about the first bit with that site retained and the others sampled, by shifting the remaining interval. The increment decreases on adding noise at the far end. Thus $b_k$ decreases with $k$, so $\bar V_n$ is nonincreasing. If the uniform growth assertion holds, $H_n$ has a positive lower bound by the [all-prime equivalence](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md), giving a positive limit for $\bar V_n$. If it fails, use any fixed unit of arbitrarily small log measure. The embedding count bounds all its masked rates by $H+o(1)$, so $\bar V_n\to0$. In this case $u_n\to0$ by (5) and (6), proving the interior condition for (3).

## The cost of moving the maximizing density

Fix any unit for a moment. Put $f_n=A_n-\phi$, and let $v_n$ be its continuous maximum. The identity

~~~math
      f_n(u)-f_{n+1}(u)
          =\frac{A_n(u)+b_n(u)-b_{2n}(u)-b_{2n+1}(u)}{n+1}           \tag{7}
~~~

has right side with Lipschitz constant at most $4L/(n+1)$. This is the reason to use a range of widths. Without averaging, the derivative in the density of a single new bit's contribution could be large.

Let $u$ maximize $f_n$ on the grid at $n$. For $j=n-1,n+1$,

~~~math
                0\le v_j-f_j(u)\ll n^{-2}.                           \tag{8}
~~~

Indeed if $w$ maximizes $f_n$ on the continuum, then $f_n(w)-f_n(t)\ge (L/10)(t-w)^2$ by concavity of $A_n$ and the quadratic price, also for a boundary maximum. Hence $|w-u|=O(n^{-3/2})$ by mesh accuracy. By (7), $f_j-f_n$ has Lipschitz constant $O(1/n)$. Consequently $f_j(t)-f_j(w)\le -(L/10)(t-w)^2+O(|t-w|/n)\le O(n^{-2})$, and $f_j(w)-f_j(u)=O(n^{-3})+O(n^{-5/2})$. This proves (8).

Return now to a native lift of the chosen modular pair at $n$. It has $v_n=\bar V_n+O(n^{-3})$, and $u_n$ is a grid maximizer there. Use its own rates to define

~~~math
       D_n=A_n(u_n)+b_n(u_n)-b_{2n}(u_n)-b_{2n+1}(u_n).
~~~

Only the proof uses the extra site of this lift. Since adjacent normalized rates at widths comparable to $n$ differ by at most $Lu_n/n$ up to an absolute factor, (7) and monotonicity give

~~~math
           \frac{T_n}{2n}\le D_n
                         \le\frac{T_n}{n}+O(u_n/n).                  \tag{9}
~~~

At density $u_n$ replacing $n$ by $n-1$ in the numerator of (7) changes it by $O(u_n/n)$ as well. Apply (8) to the same unit on each side and use $\bar V_j\le v_j$ at the neighboring widths. With $\Delta_n=\bar V_n-\bar V_{n+1}$ this gives

~~~math
            \Delta_{n-1}-O(n^{-2})
                \le \frac{D_n}{n+1}
                \le\Delta_n+O(n^{-2}).                               \tag{10}
~~~

For the right inequality compare $\bar V_{n+1}$ with $f_{n+1}(u_n)+O(n^{-2})$. For the left compare $\bar V_{n-1}$ with $f_{n-1}(u_n)+O(n^{-2})$. This allows the optimal unit to change at every width.

By (5), (6), (9) and (10), $\Delta_{n-1}/\bar V_n=O(1/n)$. Dividing (10) by $\bar V_n$ gives a summable error by (6). Each neighboring relative drop differs from the corresponding log drop by $O(n^{-2})$. Summing gives

~~~math
              \sum_{n=n_0}^N\frac{D_n}{(n+1)\bar V_n}
                       =\ln\frac{\bar V_{n_0}}{\bar V_N}+O(1).        \tag{11}
~~~

Equations (5), (6) and (9) give (1), including the unconditional partial sum bound. The Abel version follows from nonnegativity. In the failure case sum the upper bound for $\Delta_{n-1}$ in (10) from $n=N+1$ to infinity. We get

~~~math
                \bar V_N\ll \sum_{n>N} T_n/n^2+1/N .
~~~

If the limsup in (2) were zero, the sum would be $o((\ln\ln N)^3/(\ln N)^3)$ by integral comparison, contradicting (6).

## The actual split of a typical mask

Put $w_n=n(\ln\ln n)^3/(\ln n)^4$. In the failure case, along an infinite subsequence there is an absolute $c>0$ such that with probability at least $1-\exp(-c w_n^2/n)$ in $I,J$,

~~~math
          \mathsf H(X\mid X+x^nY,\ I=i,\ J=j)\ge c w_n               \tag{12}
~~~

at the realized masks $i,j$. Indeed (6), (9) and the last tail estimate give an absolute lower bound for the limsup in (2). At fixed masks the conditional entropy is the sum of the two half entropies less the total entropy. Inserting one site increases the corresponding half entropy and the total entropy each by between zero and $L$. Their difference therefore changes by at most $L$. Apply bounded differences on $2n$ independent retention indicators and (2), decreasing $c$ as necessary.

In particular for each such pair of masks a proportion at least $c w_n/(2nL)$ of the total probability lies on totals compatible with at least $\exp(c w_n/2)$ distinct first-half readings. Indeed the posterior entropy is at most $nL$ everywhere and at most $c w_n/2$ on all other totals. These readings give distinct decompositions of the same target between two ordinary subset-sum sets.

## Where the test is on a sharp profile

Suppose at the selected pairs there is $a=a_n\to0$ with $na\to\infty$ and

~~~math
       b_k(u)=\min(uL,a)+o(a)
         \qquad (n\le k\le2n,\quad 0\le u\le1)
~~~

uniformly. It suffices to have the lower estimate at $u=a/L$ and the upper estimate at $u=1$, by the one-bit bound and monotonicity. Then

~~~math
                       u_n\sim a/L,\qquad V_n\sim 9a/10 .
~~~

Indeed the function $\min(uL,a)-\phi(u)$ increases up to $a/L$ and decreases thereafter, with one-sided slopes bounded away from zero. The mesh is $o(a)$ and the perturbation is $o(a)$. Thus the test samples the profile at its corner even if $a$ tends to zero arbitrarily slowly. Under this hypothesis the sharp leading term gives $T_n=o(na)$, whereas (1) asks for summability of that relative error with weight $1/n$. For example $T_n=O(na/(\ln n)^{1+\epsilon})$ for fixed $\epsilon>0$ would suffice. The required bound on the uncertainty of the split is open.
