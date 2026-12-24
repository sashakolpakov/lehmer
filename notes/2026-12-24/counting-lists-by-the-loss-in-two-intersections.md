# Counting lists by the loss in two intersections

## A bound at every intersection size

Let $p$ be an $n$-bit prime, $x$ of order at least $n$ modulo $p$ and

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A|,\qquad s=S/n .
~~~

For $0\le h\le n$ put $`D_h=((A-A)\cap x^{-h}(A-A))\setminus\{0\}`$ and $`b_h=\ln|D_h|`$. For an ordered list $`a=(a_1,\ldots,a_k)`$ of nonzero residues let

~~~math
  F_h^+(a)=\#\{u\in D_h:a_i u\in D_h\text{ for every }i\},\qquad
  F_g^-(a)=\#\{v\in D_g:a_i^{-1}v\in D_g\text{ for every }i\}.
~~~

Write $`N_k(T;h,g)`$ for the number of lists with

~~~math
              F_h^+(a)F_g^-(a)\ge e^{b_h+b_g-T}.
~~~

The parameter $T$ measures the allowed loss in the two log counts together.

Use the [retained near-minimizers](valuation-profiles-from-high-moments-of-sums.md#products-at-different-shifts) of vanishing rate. Thus $n=2^j$, the minimum $`s_j`$ of $s$ at length $n$ satisfies $`i^3s_i\ge j^3s_j`$ for $`j<i\le 2j`$, and $`s_j\to0`$, $`s\le(1+O(1/j))s_j`$. Put

~~~math
      B=2\ln\left|\sum_{i=0}^{n/2-1}\{0,x^i\}\right|-S.
~~~

**Theorem.** Uniformly for all shifts $0\le h,g\le n$, all integers $k\ge1$ and $`0\le T\le b_h+b_g`$,

~~~math
   \boxed{\displaystyle
       \ln N_k(T;h,g)\le T+O\big(k s^{1/3}\max\{T,B\}\big).}          \tag{1}
~~~

There is always the all-ones list. In particular at $T\ge B$ the bound is $(1+o(1))T$ through $k=o(s^{-1/3})$. At $h=g=0$ and $T=B$, the [previous list estimate](simultaneous-forward-and-inverse-intersections.md#counting-lists-of-slopes-in-the-original-prime-group) gave this conclusion up to a constant times $\ln(1/s)$ using only the rate. The [product moment estimate (3)](valuation-profiles-from-high-moments-of-sums.md#an-exact-count-for-two-lists-of-intersections) has $`b_h+b_g`$ in the error in place of $`\max\{T,B\}`$. For example $`b_0\sim S`$ while $B=o(S)$.

If $k$ independent uniform draws from a set $E$ of nonzero residues pass the test with probability $\delta>0$, then

~~~math
    \boxed{\displaystyle
           s\gg\left(
            \frac{(\ln|E|-(T+\ln(1/\delta))/k)_+}{\max\{T,B\}}
                 \right)^3.}                                         \tag{2}
~~~

Indeed $`\delta |E|^k\le N_k(T;h,g)`$. The expression inside the cube uses just finite counts. To obtain uniform exponential growth it suffices to bound this expression below by a positive constant at one exact minimizer per sufficiently late retained length with small rate, by the [retained index argument](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). Finding such a lower bound remains open.

## Separating the two costs

Let $\alpha$ be the lift of degree $d$, log measure $H$, $K=\mathbb Q(\alpha)$, $O=\mathbb Z[\alpha]$. Use

~~~math
 X=S-nH,\quad R=d+\sqrt{dXs\ln(1/s)}+Xs,\quad U=T+R,\qquad
 E(U)=d\ln(2+U/d)+U/\ln(2+U).
~~~

We prove the more precise inequality

~~~math
             \ln N_k(T;h,g)\le T+O(R+k E(U)).                       \tag{3}
~~~

By the [retained estimates](valuation-profiles-from-high-moments-of-sums.md#sizes-of-the-overlaps-and-of-their-repeated-sums) and the [two losses estimate](../2026-12-23/the-loss-on-both-sides-of-a-retained-length.md#two-counts-from-the-same-multiplier),

~~~math
 H\sim s,\qquad X\sim B,\qquad d\le R\ll Xs^{1/3}/\ln(1/s),
                  \qquad \ln d\gg s^{-1/3}\ln(1/s).
~~~

Thus $E(U)\ll s^{1/3}\max(T,B)$, by monotonicity and $d/\max(T,B)\ll s^{1/3}/\ln(1/s)$. This gives (1).

Lift each $`D_h`$ to $`C_h`$ in $O$ as in the cited estimates. Products of two differences are identified exactly by reduction, since a nonzero difference of such products has log absolute norm at most $`2nH+d\ln(2n^2)<\ln p`$. For each counted list both witness sets are nonempty. Dividing the lift of $`a_i u`$ by the lift of $u$ gives $`\beta_i\in K^\times`$ independent of the forward witness by cross multiplication. The backward witnesses give the reciprocals by the same test. The lifted list determines the original list.

Define the actual losses

~~~math
         t_+=b_h-\ln F_h^+(a),\qquad t_-=b_g-\ln F_g^-(a),
                         \qquad t_++t_-\le T .
~~~

Put $`\beta_0=1`$. In the maximal order, define integral ideals $`\mathfrak a_+`$ and $`\mathfrak a_-`$ by the exponents

~~~math
     v_{\mathfrak p}(\mathfrak a_+)=-\min_{0\le i\le k}v_{\mathfrak p}(\beta_i),
     \qquad
     v_{\mathfrak p}(\mathfrak a_-)=\max_{0\le i\le k}v_{\mathfrak p}(\beta_i).
~~~

Call a direction large if the log number of witnesses is greater than $C R$ for a sufficiently large fixed $C$. In a large forward direction we claim

~~~math
 \ln N\mathfrak a_+\le t_++O(R),\qquad
     \sum_{\sigma:K\hookrightarrow\mathbb C}\ln^+|\sigma\beta_i|
                                 \le t_++O(R)\quad(1\le i\le k).  \tag{4}
~~~

Here $N$ on an ideal denotes its absolute norm. The first inequality charges **one** ideal for the entire list. The second can be used one coordinate at a time. For a large backward direction use $`\mathfrak a_-`$, $`t_-`$ and $`\beta_i^{-1}`$.

## The metric for two copies of a word

Use the [Lewis matrix and exterior bound](the-affine-overlap-of-steps-from-the-growth-of-two-binary-words.md#counting-pairs-by-a-lattice-of-relations) $M$ for the $n$ power columns in the basis of $O$, and let $P$ be multiplication by $\alpha$. Set

~~~math
     Q_h=M^{-1}+(P^h)^{\mathsf T}M^{-1}P^h,\qquad
     V_h=M+P^h M(P^h)^{\mathsf T},\qquad
                   \ell(V)=\tfrac12\ln\det V .
~~~

Each lifted member of $`D_h`$ has $`Q_h`$-norm at most $2\sqrt{2d}$. We need the upper bound

~~~math
              -\ell(Q_h)=2\ell(M)-\ell(V_h)\le b_h+O(R).            \tag{5}
~~~

The equality follows by exchanging the rectangular factors inside a determinant of identity plus a product. The [volume comparison (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) gives $\ell(M)\le S+O(R)$. To bound the other determinant, lift one representative per value of $A+x^h A$ and attach a half-open unit cube centered there. The cubes are disjoint. In metric $`V_h^{-1}`$ their union lies in a translate of a ball of radius $3\sqrt d$. Indeed both summands after centering fit balls of radius $\sqrt d$ by the two matrix inequalities defining $`V_h`$, and the first $d$ power columns give the same bound for the unit cube. Thus

~~~math
                 \ln|A+x^h A|\le\ell(V_h)+O(d).
~~~

In a largest fiber of the sum on $A^2$, subtract one fixed second summand before dilation from all the second summands. The differences are distinct members of $`D_h\cup\{0\}`$. Therefore $`2S-\ln|A+x^h A|\le\ln(1+|D_h|)`$, proving (5).

Multiplication by $\alpha$ has log exterior norms bounded above by $O(s)$ in metric $M^{-1}$. This also holds in $`Q_h`$ by restriction to the invariant graph $u\mapsto(u,P^hu)$ in two copies. The same argument applies to $`Q_h`$ plus its pullback by multiplication by any one $`\beta_i`$.

For any finite-index lattice $I\subseteq O$ invariant in both directions under $\alpha$, and either such metric $Q$, the log count in a ball about zero of radius $O(\sqrt d)$ is at most

~~~math
             \big(-\ell(Q)-\ln[O:I]\big)_+ + O(d).                  \tag{6}
~~~

Indeed the [invariant span argument and Gaussian estimate (13)](deleting-an-interval-from-the-ordinary-subset-sums.md#from-invariant-subspaces-to-every-lattice) bound this count in logarithms by minus the least log covolume on sublattices plus $O(d)$. Adding successive translates of a minimizing lattice raises its log covolume by at most $O(s)$ per step by submodularity. Within $d$ steps the span stabilizes, hence is zero or the whole field. Saturating in $I$ then gives (6).

Use first $`I=\{u\in O:\beta_i u\in O\text{ for all }i\}`$ and $`Q=Q_h`$. All forward witnesses are counted. The [determinant argument for a nonmaximal order](simultaneous-forward-and-inverse-intersections.md#a-common-graph-for-each-direction) gives $`\ln[O:I]\ge\ln N\mathfrak a_+`$. For the second assertion of (4) retain just one $i$ in defining $I$, using $`Q_h`$ plus its pullback by multiplication by $`\beta_i`$. All forward witnesses still fit. The increase of $\ell$ is at least $`\sum_\sigma\ln^+|\sigma\beta_i|`$. Indeed in orthonormal coordinates for $`Q_h`$ the increase is half the log determinant of $`1+L^*L`$ for the multiplication matrix $L$. It dominates the log product of singular values above one, hence the log product of eigenvalue moduli above one by exterior powers. Apply (5)–(6) in the two cases. For a large direction the positive part in (6) must be active, giving (4).

## Encoding the list

We record two elementary counts. An ordered pair of integral ideals with product of norms at most $e^V$, $V=O(U)$, costs at most $V+O(E(U))$ nats. This follows by summing reciprocal norms to exponent $1+d/U$ and using $`\zeta_K(1+d/U)\le(1+U/d)^d`$ by Euler factors. The same bound holds for one ideal.

An integral ideal with log norm $O(U+d\ln(2d))$ has at most $\exp(O(E(U)))$ divisors supported on prime ideals of norm greater than $U^{1/4}$. Indeed there are $O(U/\ln(2+U)+d)$ such prime factors with multiplicity, and one can choose a sublist. If the log norm is $O(U)$ the same divisor bound holds without the support restriction. For $d\ge\sqrt U$ there are $O(d)$ prime ideals of norm at most $U^{1/4}\le\sqrt d$ by the [small-prime estimate (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit). For $`d<\sqrt U`$ there are at most $d U^{1/4}\le U^{3/4}$. Allocating $O(U)$ exponents over these coordinates costs $O(E(U))$ nats by the binomial bound.

**Both directions large.** Record the two ideals at cost $T+O(R+E(U))$ by (4). Each $`(\beta_i)\mathfrak a_+`$ is an integral divisor of $`\mathfrak a_+\mathfrak a_-`$. Record it at cost $O(E(U))$. By (4) the sum of the absolute logs of the embedding moduli of $`\beta_i`$ is $O(U)$. Rounding down their base-two logs costs $O(d\ln(2+U/d))$ nats by counting signed integer vectors of bounded one-norm. For a fixed principal fractional ideal and fixed bins, divide all candidates by one of them. The resulting units have embedding moduli at most two and mutual distance at least one in the maximum embedding norm by the integral norm of a difference. Packing costs $O(d)$ more nats. This proves (3) in this case.

**Only the backward direction large.** Record a forward witness $`u\in C_h`$ at cost $`b_h\le t_++O(R)`$ and the single ideal $`\mathfrak a_-`$ at cost $`t_-+O(R+E(U))`$. For clarity, the counts of such pairs may be bounded with $`V=T-b_h+O(R)`$ in the one-ideal estimate. Now $`w_i=\beta_i u\in C_h`$ and $`(w_i)`$ divides $`(u)\mathfrak a_-`$. The [norm estimate (7)](valuation-profiles-from-high-moments-of-sums.md#bounding-the-norms-of-the-lifted-elements) bounds the log norm of this latter ideal by $O(U+d\ln(2d))$, since $`Y_h=S-hH\sim b_h=O(U)`$. Thus the valuations of $`w_i`$ above the cutoff $U^{1/4}$ cost $O(E(U))$ nats.

For the small primes and the archimedean bins together use the [profile estimate (5) and repeated sums (6)](valuation-profiles-from-high-moments-of-sums.md#a-profile-bound-for-an-arbitrary-finite-set) on $`C_h`$. Take $m$ equal to the number of these coordinates, at least $d$ when counting embeddings separately, and $l=\max(2,\lceil U/m\rceil)$. The estimates give a cost

~~~math
                O(U/l+m\ln(2l))=O(E(U))
~~~

by the same two prime counts as above. Packing again gives an additional $O(d)$ per entry. This recovers the list by division by $u$. Interchange the two directions and invert the list for the other case of just one large direction.

**Neither direction large.** Here $`b_h+b_g\le T+O(R)`$ and $`Y_h+Y_g=O(U)`$. Use the [exact product identity (2) and two-factor estimate (8)](valuation-profiles-from-high-moments-of-sums.md#an-exact-count-for-two-lists-of-intersections). The largest product multiplicity costs $O(E(U))$ nats by (8), which applies since $S+d\ln(2d)=o(n)$. Thus the identity gives $`\ln N_k(T;h,g)\le T+O(k E(U))`$ for the whole family at these parameters.

Taking the union of the four cases adds at most $\ln4$. This proves (3) and hence (1)–(2).
