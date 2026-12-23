# A finite list from small doubling on a fraction of the subset sums

Let $A$ consist of all binary sums of a list of $n$ elements. A subset $B$ with small doubling and positive relative size forces a bound on the doubling of **the whole support**. For a list of consecutive powers in a prime cycle this gives a degree bound whose main term has constant one. We apply it to [simultaneously disjoint representations](simultaneous-rounding-for-disjoint-binary-representations.md#the-finite-test).

## Flipping a maximal set of positions

Let the list be $`a_1,\ldots,a_n`$ in an abelian group. For nonempty $B\subseteq A$ put

~~~math
   m=\ln\frac{|A|}{|B|},\qquad
   k=\ln\frac{|B+B|}{|B|},\qquad
   r=(1+k)\ln(2+k).
~~~

For all integers $\ell\ge1$, using $\ell A$ for an iterated sumset, we have

~~~math
        \boxed{\displaystyle
           \ln\frac{|\ell A|}{|A|}\ll (m+r)\ln(2\ell n).}                      \tag{1}
~~~

Use [Raghavan, Theorem 1.4 and Question 1.2](https://arxiv.org/pdf/2512.11217v2#page=2) to cover $B$ by $\exp(O(r))$ translates of a convex coset progression $P$ of dimension $a=O(r)$ and size at most $`\exp(O(r))|B|`$. Take $B'$ to be the part in a most populated translate, and put $D=B'-B'$. Then

~~~math
            \ln(|A|/|B'|)\le m+O(r),\qquad D\subseteq P-P.
~~~

First suppose multiplication by two is injective. Choose an inclusion-maximal set $I$ of positions such that

~~~math
     \sum_{i\in I} u_i a_i\in D,\quad
           u_i\in\{-2,-1,0,1,2\}
         \quad\Longrightarrow\quad u_i=0\ \text{for all }i.
~~~

Fix one word for each $b\in B'$. For each of these words flip the bits in an arbitrary subset of $I$. The resulting $`|B'|2^{|I|}`$ readings in $A$ are all different. Indeed each differs from its original by a signed word on $I$. Equality of two readings puts the difference of the signed words in $D$. All its coefficients vanish, so the originals agree and the positions flipped are identical. Thus $`|I|\ln 2\le m+O(r)`$.

By maximality, for $j$ outside $I$ either $`a_j`$ or $`2a_j`$ is a linear combination of the selected terms with coefficients of magnitude at most two, plus a member of $D$. Consequently every $`2a_j`$, including those with $j\in I$, has such an expression with coefficients of magnitude at most four and error in $D+D$. Doubling every member of $\ell A$ gives

~~~math
            |\ell A|\le(8\ell n+1)^{|I|}\,|(2\ell n)(P-P)|.
~~~

For each integer $h\ge1$, $`|h(P-P)|\le(4h+1)^a|P|`$. Indeed, modulo the subgroup in the progression, the set is covered by the image of the lattice points in $2hQ$ for the defining symmetric convex body $Q$. A maximal subset of these points with pairwise differences outside $Q$ has size at most $(4h+1)^a$ by packing translates of $Q/2$. Translates of the lattice points in $Q$ by this subset give the cover. This counts images even if the progression is improper. This proves (1).

There is also a version valid with **arbitrary torsion**. Choose $I$ by the same maximality rule using coefficients in $`\{-1,0,1\}`$. Now the translates of $B'$ by the $`2^{|I|}`$ subset sums on $I$ are disjoint. Their union lies in the support with digits enlarged from binary to ternary just on $I$. Each enlargement costs a factor at most $3/2$. Indeed for any finite set $X$ and one term $g$, the new points from $X+2g$ outside $X\cup(X+g)$ inject by subtraction of $g$ into $(X+g)\setminus X$, which has size at most half that of $X\cup(X+g)$. Thus $`|I|\ln(4/3)\le m+O(r)`$. By maximality each generator lies in a signed sum on $I$ plus $D$. Count $\ell A$ directly as above to obtain (1), with no assumption on the doubling map.

## A degree bound for a small part of one row

Now let $p$ be an $n$-bit prime, $x$ have order at least $n$ and $`a_j=x^{j-1}`$ in $`\mathbb F_p`$. Put $`S=\ln|A|`$. Assume

~~~math
        S\le10^{-5}n,\qquad m+k\le 2n/(\ln n)^7 .                     \tag{2}
~~~

At all sufficiently large widths there is a nontorsion algebraic unit $\theta$ reducing to $x$, of degree $d$ and log Mahler measure $H$, with the same equality partition of binary words. For every integer $2\le t\le n$ write $`k_t=\ln(|tB|/|B|)`$. Uniformly,

~~~math
 \boxed{\begin{aligned}
     nH&\le S\le nH+d\ln(8n),
     \\ d\ln t&\le k_t+O\left(
        \frac{(d\ln(8n)+m)d\ln(8n)}S+\frac dn\right)
             =k_t+o(d).
 \end{aligned}}                                                       \tag{3}
~~~

In particular $d\le (1+o(1))k/\ln 2$. The additive error in (3) tends to zero when $m+k\le\sqrt n/(\ln n)^3$.

Indeed the [all-prime estimate](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) give
$S\gg n(\ln\ln n/\ln n)^3$, using positivity at bounded degree. By (1),

~~~math
      \kappa=\ln(|A+A|/|A|)\ll (m+r)\ln(4n)
                           \ll n/(\ln n)^5 .
~~~

Thus $\kappa\ln(8n)=o(S)$. The [prime-cycle lift](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#in-one-prime-cycle) supplies the unit with $d\ll\kappa$ and $nH\le S$. The reverse estimate follows by adding a fundamental cell on the power basis to the lifted support as in [the box estimate](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#choosing-the-length-and-returning-to-the-prime). Put $`D_0=d\ln(8n)`$. All equalities in $tB$ agree with the lifted equalities since a nonzero difference would have absolute norm at most $`(tn)^d e^{nH}<p`$.

Apply [inequality (4) in the number field](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#a-bound-in-the-number-field) to the uniform law on the lift of $B$ with the scalar $\beta=t-1$. Its min-entropy is $s=S-m$, so $`0\le\Delta=nH+D_0-s\le D_0+m`$. Take

~~~math
        R=n,\qquad J=\lfloor nH/(3D_0)\rfloor .
~~~

The scale condition holds since $`d\ln(t-1)+d\ln R\le2D_0`$ and $`D_0=o(nH)`$. The residue contribution is nonnegative. Since $B+(t-1)\cdot B\subseteq tB$ with the dot denoting scalar multiplication, we obtain

~~~math
             k_t\ge d\ln t-3\Delta/J-d\ln(1+1/n).
~~~

This proves (3), including the relative error by $d\ll n/(\ln n)^5$ and the lower bound on $S$. Use $t=2$ first to get $d=O(k)$, then substitute back to obtain the asserted absolute error.

## Disjoint tuples

Fix $q\ge3$. Suppose **every** ordered $(q-1)$-tuple from $B$, repetitions allowed, has representations by pairwise disjoint subsets of the positions. Allow arbitrary sizes for now. Let $`\rho=|B|/|A|`$ and $m=-\ln\rho$. Then

~~~math
      (q-1)B\subseteq A,\quad B+B\subseteq A,\quad
      |B|^{q-1}\le q^n,\quad
      S\le n\frac{\ln q}{q-1}+m.                                      \tag{4}
~~~

The count uses one color for each target and a spare color. Each assignment has just one ordered list of readings. Disjointness permits taking the union for any sublist.

For all sufficiently large $q$ and $n$, with absolute thresholds, either
$`\rho<\exp(-n/(\ln n)^7)`$ or we have a unit as in (3) with

~~~math
       \boxed{\displaystyle
          d\big(\ln(q-1)-o(1)\big)\le m,\qquad
          0\lt H\le\frac{\ln q}{q-1}+\frac mn.}                      \tag{5}
~~~

Indeed $`k,k_{q-1}\le m`$ and (2) follows from (4) in the second case. We may assume $q\le n$, since otherwise $`|B|\le1`$ by repeated requests for any nonzero element. Indeed more than $n$ requests are impossible, and $n$ nonempty disjoint requests force singleton sets whose readings are distinct by the order assumption. The resulting bound contradicts the lower bound on $S$ in that case. Now take $t=q-1$ in (3).

Thus for fixed $q$ sufficiently large and any fixed $\epsilon>0$, every example with $\rho\ge\epsilon$ at sufficiently large widths comes from a **finite list** of units satisfying

~~~math
             d\le\left\lfloor\frac{\ln(1/\epsilon)}{\ln(q-1)}\right\rfloor,
             \qquad H\le\frac{\ln q}{q-1}.
~~~

Indeed the degree bound follows by integrality. With this degree bound and $H\le1$ the coefficients of a minimal polynomial are bounded by $`e\,2^d`$. Finiteness then permits dropping the vanishing additive error in the measure bound as well.

There is also an absolute $c>0$ such that for all sufficiently large $n,q$,

~~~math
 \boxed{\displaystyle
       \rho\le\max\left\{
          \exp\left(-\frac n{(\ln n)^7}\right),
          \ (q-1)^{-\exp(c q^{1/3}(\ln q)^{2/3})}
                            \right\}.                                \tag{6}
~~~

In the second case of (5) we have $m=o(S)$ by the lower bound on $S$. Thus $H\le2\ln q/(q-1)$ by (4). As $q$ grows the degree tends uniformly to infinity. The [degree estimate](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $\ln d\gg(q/\ln q)^{1/3}\ln\ln d$. First use $\ln\ln d\ge1$ to see $\ln\ln d\gg\ln q$, then substitute this back and decrease $c$ to absorb the error in (5).

## A generating function and the missing step

For the original test let $`R_q(p,x)`$ impose the additional condition of exactly $\lfloor n/q\rfloor$ positions per representation. Define

~~~math
 \begin{aligned}
       b_{n,q}&=\max_{p\text{ of }n\text{ bits},\,\mathop{\mathrm{ord}}_p(x)\ge n}
                          R_q(p,x),
       \\ r_q&=\limsup_{v\uparrow1}(1-v)\sum_{n\ge2} b_{n,q}v^{n-2},
                \qquad G(z)=1+\sum_{q\ge3} r_q z^q .
 \end{aligned}
~~~

Use zero for an empty maximum. The upper Abel limit is taken **first**, at each fixed $q$. By (6),

~~~math
        0\le r_q\le(q-1)^{-\exp(c q^{1/3}(\ln q)^{2/3})}
                        \qquad(q\text{ sufficiently large}).          \tag{7}
~~~

Indeed any fixed initial segment of widths gets weight tending to zero. In particular $G$ is entire of order zero. More precisely as $R\to\infty$,

~~~math
       \ln G(R)\ll \ln R\,\frac{(\ln\ln R)^3}{(\ln\ln\ln R)^2}.
~~~

To see this, split at $Q=\lceil C(\ln\ln R)^3/(\ln\ln\ln R)^2\rceil$ for a sufficiently large constant $C$. Above $Q$, the exponent $c q^{1/3}(\ln q)^{2/3}$ exceeds $2\ln\ln R+2\ln q$ for large $R$, so $`r_q R^q\le2^{-q}`$. Bound the initial terms using $`r_q\le1`$.

The [simultaneous rounding theorem](simultaneous-rounding-for-disjoint-binary-representations.md#the-finite-test) gives

~~~math
 \begin{aligned}
   &\exists\,\eta>0,\quad S\ge\eta n
          \quad\text{at all sufficiently large eligible inputs}
    \\ &\quad\Longleftrightarrow\quad
        r_q=0\ \text{for some fixed }q\ge3
    \\ &\quad\Longleftrightarrow\quad G\text{ is a polynomial}
    \\ &\quad\Longleftrightarrow\quad
              \liminf_{R\to\infty}\frac{\ln G(R)}{\ln R}<\infty .
 \end{aligned}                                                        \tag{8}
~~~

Indeed under growth (4) gives exponential decay in $n$ at every sufficiently large fixed $q$. Under failure, for each fixed $q$ the rounding theorem gives a positive lower bound at every sufficiently large width, even on averaging over the primes in the smaller order window there. The last equivalence uses nonnegativity, since a single positive coefficient forces the lower limit to be at least its index. All statements here also hold with an ordinary upper limit over widths in place of the upper Abel limit, or with arbitrary sizes in the tuple condition.

The remaining step is to bound the quotient in (8) along some unbounded sequence. Estimate (7) alone allows infinitely many positive coefficients.
