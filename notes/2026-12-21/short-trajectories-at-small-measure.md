# Short trajectories at small measure

## The loss at and just beyond one word length

Let $Q$ be a monic irreducible integer polynomial of degree $m$ with unit constant coefficient and sufficiently small **positive** log Mahler measure $H$. Write $T$ for multiplication by $X$ on $\mathbb Z[X]/(Q)$ in the power basis. For integers $B\ge2$ and $r\ge0$ put

~~~math
       W_r=\{z\in\mathbb Z^m:\ \|T^jz\|_\infty\lt B
                              \text{ for }0\le j\le r\}.
~~~

The bounds below also apply to the [surviving residues in a proper box](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-unique-rational-transition) when their transition polynomial is such a $Q$. Indeed the initial word is unique and every move then agrees with $T$. The irreducibility assumption holds automatically for a nonzero trajectory in the [finite list](the-finite-degree-gap-inside-the-abel-coefficients.md) with $m\le k$ and $B=2^k$, where the other hypotheses still need to be checked.

Put $U=H^{-1/3}$. With absolute constants we have

~~~math
      \boxed{\displaystyle
        \frac{\ln |W_m|}{m}
              \ll \frac{\ln B+\ln U}{U}\,\ln B .}                 \tag{1}
~~~

For fixed digits this tends to zero as $H\to0$. Over any fixed additional fraction of the word length the improvement is exponential in $U$. There is an absolute $c>0$ such that for $0<\epsilon\le1$,

~~~math
 \boxed{\begin{gathered}
    r\ge(1+\epsilon)m,\qquad
      \ln B+\tfrac12\ln(8/\epsilon)\le c\epsilon U
     \\[2pt]
       \Longrightarrow\qquad
                \ln |W_r|\ll m\exp(-c\epsilon U).
 \end{gathered}}                                                    \tag{2}
~~~

The same constants work without fixing $\epsilon$ in advance.

## Longer times and growing digits

For $u=r/m\ge3$ there is an absolute $c_1>0$ such that, putting

~~~math
 \begin{aligned}
        L&=(u-2)H+c_1 U\ln\min(u,1/H),
        \\ b&=\ln B,\qquad D=L-b ,
 \end{aligned}
~~~

we have

~~~math
 \boxed{\begin{aligned}
     D<0&:\qquad \ln |W_r|\le m(b-L)+O(m),
     \\ D\ge0&:\qquad \ln |W_r|\ll m(1+D)e^{-2D}.
 \end{aligned}}                                                     \tag{3}
~~~

In fact $D>\tfrac12\ln m$ implies $`W_r=\{0\}`$. The second bound in (3) replaces a dimension-sized error by one that falls with the excess $D$.

For $B=2^k$ and $r=mk$ we obtain, with another absolute $c_2>0$,

~~~math
      3\le k\le c_2 U\ln U
            \quad\Longrightarrow\quad
          \ln |W_{mk}|\ll m\exp(-c_2 U\ln k).                         \tag{4}
~~~

Indeed for $c_2$ small and $U$ large this range gives $k<1/H$ and $b\le (c_1/2)U\ln k$, using monotonicity of $k/\ln k$ for $k\ge3$. Thus any fixed lower bound $\ln|W_{mk}|\ge\eta m$ with $\eta>0$ forces $H\gg(\ln k/k)^3$ as $k\to\infty$, uniformly in the degree. This follows by inversion of $U\ln U$, or by splitting at $U=\sqrt k$.

In particular, when $k\to\infty$ and $H\to0$, (3) gives the stronger necessary condition

~~~math
         \ln |W_{mk}|\ge(1-o(1))mk\ln 2
              \quad\Longrightarrow\quad
                   \frac{k}{U\ln U}\longrightarrow\infty .
~~~

Indeed (4) forces $k>c_2U\ln U$, and then $\ln\min(k,1/H)\ge\ln U$ eventually. The second line of (3) cannot give such a large count, and the first forces $U\ln U=o(k)$. Thus on every range $k\le C U\ln U$ with $C$ fixed we obtain a loss proportional to $mk$, strengthening the [degree-uniform fourth-root saving (7)](trading-long-runs-for-ordinary-binary-subset-sums.md#a-loss-uniform-in-the-degree-of-an-irreducible-transition) there. The constant can deteriorate with $C$. Obtaining a fixed proportion when $k/(U\ln U)\to\infty$ remains open.

## The angular contribution at every width

Let $f(s)$ be the logarithm of the volume of the first $s$ coefficient shifts of $Q$. In particular $s$ counts shifts, so their ambient word length is $m+s$. Put $E(s)=f(s)-sH$. For all integers $s\ge1$,

~~~math
        E(s)\gg m U\ln\left(1+\min\{s/m,1/H\}\right).                \tag{5}
~~~

Here are the inputs to (5). As in the [proof of the short angular signal (10)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree), take

~~~math
                    N=\lfloor c_0 m H^{-4/3}\ln(1/H)\rfloor
~~~

with a sufficiently small absolute $c_0>0$. The [fourth-root volume inequality (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives $f(N)+m\gg c_0^{1/4}m U\ln(1/H)$. Consequently $E(N)\gg mU\ln(1/H)$ after subtracting $NH+m$. For $Am\le s\le N$ with a sufficiently large absolute integer $A$, the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
                E(N)\ll
          \frac{\ln(N/m)}{\ln(s/m)}\,\big(E(s)+m\big).
~~~

Equivalently this follows from (2) of that note by taking the frequency cutoff at least $s$. Since $\ln(N/m)\asymp\ln(1/H)$ this proves (5) in that range. The excess is nondecreasing and concave with $E(0)=0$. Indeed the orthogonalized lengths are nonincreasing by shifting the preceding approximation, and their logs are at least $H$ by Jensen and Parseval on monic multiples of $Q$. Use concavity below $Am$ and monotonicity above $N$.

## Varying the scale of the counting metric

We recall the [shortening argument](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#counting-by-shortening-two-time-intervals) and give the needed dependence on scale. Use a family of Euclidean norms $|\cdot|_h$ on $\mathbb R^m$ for which both the identity and $T$ contract from $h$ to $h-1$. At each $h$ take a sublattice $J_h$ of $\mathbb Z^m$ of greatest rank among those of minimum determinant in this metric. Include rank zero with determinant one. Minima exist by discreteness in exterior powers and the lattices are saturated. Write $\delta_h$ for this minimum. Then

~~~math
                 J_h+T J_h\subseteq J_{h-1},\qquad
                           \delta_h\ge\delta_{h-1}.                   \tag{6}
~~~

In fact every orthogonal quotient of a minimizer by a primitive sublattice has determinant at most one by testing the kernel. Every nonzero sublattice in the orthogonal projection of $\mathbb Z^m$ off $J_{h-1}$ has determinant strictly above one by lifting. Project either image of $J_h$ off $J_{h-1}$ and apply the quotient bound. Saturation gives inclusion, and the identity contraction gives the determinant inequality.

Since $Q$ is irreducible, $T$ has no nonzero proper invariant rational subspace. Therefore at every shortening from an intermediate positive rank the rank increases by at least one. In particular for $1\le q\le m$,

~~~math
         \mathop{\mathrm{rank}} J_N\ge q
                    \quad\Longrightarrow\quad
                 J_{N-m+q}=\mathbb Z^m                               \tag{7}
~~~

whenever these norms are defined. Here and below $N$ denotes the initial length of the norm family.

Suppose $W_r$ lies in the ball $|z|_N\le\sqrt m e^{-v}$ for $v\ge0$. A lattice is weakly stable if all sublattice determinants are at least one. The projection off $J_N$ is weakly stable, as is the dual of $J_N$ in its span by the quotient inequality. We use [Letwin, Reis and Rothvoss, Corollary 4.4 (4.6)](https://arxiv.org/pdf/2610.29238#page=19), which bounds the Gaussian sum with weights $\exp(-\pi a|z|^2)$ on a weakly stable lattice of dimension $j$ by $(1-e^{-a/(2e)})^{-j}$ for $a>0$.

First, the Gaussian mass at $a=1$ on every translate of $J_N$ in its span is at most $`7^{\mathop{\mathrm{rank}}J_N}/\delta_N`$ by Poisson summation. Summing over the projection and using the radius gives

~~~math
                     \ln |W_r|\le -\ln\delta_N+O(m).
~~~

Second, in the projection alone take $a=4e(1+v)$. The log count of distinct projections is at most

~~~math
                  \pi a m e^{-2v}-m\ln(1-e^{-a/(2e)})
                                  \ll m(1+v)e^{-2v}.
~~~

A fiber lies in an affine space of dimension $`\mathop{\mathrm{rank}} J_N`$ in the original digit coordinates. Choose that many coordinate projections injective on the space. Since these coordinates at time zero are integers of magnitude below $B$, we obtain

~~~math
        \ln |W_r|\le
           (\mathop{\mathrm{rank}}J_N)\ln(2B-1)+O(m(1+v)e^{-2v}).       \tag{8}
~~~

If $J_N=0$, weak stability also gives minimum nonzero length at least one. Thus a radius strictly below one forces the zero trajectory alone.

## Two short intervals of words

We first prove (1) and (2). Choose $m\le r\le2m$ and $1\le q\le m$, and put

~~~math
              a=\min(m,r-m+q),\qquad
              l=\lceil a/2\rceil,\qquad N=r-l+1 .
~~~

For $1\le h\le N$ and a fixed $\tau>0$ use the norm

~~~math
        |z|_h^2=\frac{1}{2N\tau^2}\sum_{0\le j\lt h}
                     \left(\|T^jz\|_2^2+\|T^{j+l}z\|_2^2\right).
~~~

Both contractions hold by inclusion of index sets and the initial radius for $W_r$ is at most $\sqrt m B/\tau$. Write $h_0=N-m+q\ge a/2$. At $h_0$ the log determinant of the full integer lattice in this norm is at least

~~~math
             \frac12\ln\det(I+(T^l)^{\mathsf T}T^l)
                      -m\ln\tau-\frac m2\ln(2N/h_0).                  \tag{9}
~~~

Indeed the unscaled summands in the matrix of the squared norm are the congruences of $I+(T^l)^{\mathsf T}T^l$ by $T^j$, all with equal determinant since $T$ is unimodular. Apply concavity of log determinant to their average.

The first term in (9) is at least $f(l)$. To see this, use $\det(I+(T^l)^{\mathsf T}T^l)=\det(I+T^l(T^l)^{\mathsf T})$. The columns of $[I,T^l]$ include every power from $1$ through $X^{m+l-1}$ in the power basis since $l\le m$. Removing duplicates only decreases the row Gram matrix. The remaining $m$ by $m+l$ matrix maps $\mathbb Z^{m+l}$ onto $\mathbb Z^m$ with integral kernel the first $l$ shifts of $Q$ and their integer span. Thus its row volume is $\exp(f(l))$ by complementary minors, or by completing a basis of the kernel.

By (5), $f(l)\gg aU$. Since $N\le2m$ and $h_0\ge a/2$, (7) and (9) imply for an absolute $c_3>0$ that

~~~math
       \ln\tau+\tfrac12\ln(8m/a)< c_3(a/m)U
                       \quad\Longrightarrow\quad
                         \mathop{\mathrm{rank}} J_N\lt q.                  \tag{10}
~~~

For (2) we may shorten $r$ to $\lceil(1+\epsilon)m\rceil$. Take $q=1$ so that $a/m\ge\epsilon$, and $\tau=B e^{c\epsilon U}$ with $c<c_3/3$. The hypothesis in (2) gives (10), hence $J_N=0$. Equation (8) with $v=c\epsilon U$ proves (2).

For (1) set $r=m$, $\tau=BU$ and

~~~math
            q=\left\lceil C m\frac{\ln B+\ln U}{U}\right\rceil
~~~

with a sufficiently large absolute $C$. If $q>m$ then (1) follows from the trivial digit bound. Otherwise $a=q$, and $\ln(8m/a)\le\ln(8U)$ for small $H$. This gives (10). Since the rank is strictly below $q$, it is at most $Cm(\ln B+\ln U)/U$. Use (8) with $v=\ln U$ to get (1).

## Two scalar intervals retain the angular and radial terms together

Now $u=r/m\ge3$. Let $\lambda$ extract the final power coordinate. Take

~~~math
       N=\min(r+1,\lfloor m/H\rfloor),\qquad
                           l=r+1-N ,
~~~

and for $m\le h\le N$ use

~~~math
          |z|_h^2=\frac{m}{2N\tau^2}
                 \sum_{j=0}^{h-1}
                    \big(|\lambda T^j z|^2+|\lambda T^{l+j}z|^2\big).
~~~

The first $m$ observations give an integral invertible map of determinant $\pm1$, since the leading digits recover the initial coordinates in reverse order by triangular substitution. Again both contractions hold and $W_r$ has initial radius at most $\sqrt m B/\tau$.

If $J_N$ is nonzero, (7) gives the full lattice at $h_0=N-m+1$. The map $z\mapsto(\lambda T^j z)_{j<h_0}$ sends $\mathbb Z^m$ onto the lattice of integral sequences satisfying the recurrence $Q$. Indeed the first $m$ entries are arbitrary and the recurrence extends them uniquely. Its orthogonal integer lattice is the saturated span of the first $h_0-m$ shifts of $Q$, by monic division. Thus the log determinant in the first unscaled observation metric alone is $f(h_0-m)$ by the [scalar sequence lattice calculation](trading-long-runs-for-ordinary-binary-subset-sums.md#a-lattice-of-scalar-sequences).

Adjoining the second set of observations increases the log determinant by at least $lH$. Indeed in the first observation metric let $s_i$ be the singular values of $T^l$. The volume multiplier of the graph is $\prod_i(1+s_i^2)^{1/2}$, at least the product of all the expanding eigenvalue moduli of $T^l$ by the exterior power comparison. This product is $\exp(lH)$ in every metric. Thus the full log determinant at $h_0$ is at least

~~~math
        (r-2m+2)H+ E(N-2m+1)-m\ln\tau-\tfrac m2\ln(2N/m).
~~~

Here $N/m\asymp\min(u,1/H)$ and $N\ge3m$. Hence (5) gives $E(N-2m+1)\gg m U\ln\min(u,1/H)$. Since $U$ is large, this absorbs the normalization term $\tfrac m2\ln(2N/m)$ with at least half of the lower bound left over. This is why we stop increasing the window length at $m/H$ but keep the separation between windows. The full log determinant is at least $m(L-\ln\tau)$ for an absolute $c_1>0$ as in (3).

Take $\tau=B$ first. By (6) and the full determinant bound if $J_N\ne0$, or directly if $J_N=0$, we get $\ln\delta_N\ge\min(0,mD)$. The count before (8) proves the first line of (3), and handles $D=0$. For $D>0$ take $\tau=B e^v$ with $0<v<D$. The full log determinant at $h_0$ would be positive if $J_N\ne0$, impossible for a minimum which includes rank zero. Hence $J_N=0$. Apply (8) and let $v$ increase to $D$. If $D>\tfrac12\ln m$, choose $v$ strictly between them to obtain the claimed zero trajectory conclusion.

## A deduction for the coefficients of the series

Let $h_k$ be the least positive log Mahler measure of algebraic units through degree $k$ and use the [finite coefficients](the-finite-degree-gap-inside-the-abel-coefficients.md#at-one-digit-size) $a_c(k)$, which maximize $\lceil |W_{cmk}|^{1/m}\rceil$ for $B=2^k$ over the specified inputs with $m\le k$. If $h_k\to0$, then uniformly for positive integers $c$ and all sufficiently large $k$, for an absolute $c_4>0$,

~~~math
 \boxed{\displaystyle
      \ln a_c(k)\le
       \left(k(\ln2-c h_k)-c_4 h_k^{-1/3}\ln(1/h_k)\right)_++O(1).} \tag{11}
~~~

Indeed the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) gives $h_k\gg(\ln\ln k/\ln k)^3$, treating bounded degrees by finiteness at bounded measure. Thus $1/h_k<k$ and $k h_k\gg h_k^{-1/3}\ln(1/h_k)$ with the ratio tending to infinity. Every nonzero trajectory at this duration has an irreducible transition by the cited coefficient argument. Write $H$ for its log measure. When $H\le 2h_k$, the transition is a unit for large $k$, since otherwise $H\ge\ln2$. Apply (3) at $u=ck$, using $H\ge h_k$. This gives (11) in this case, including the cost of the ceiling.

When $H>2h_k$, the [trajectory bound before taking the infimum](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#paying-for-every-expanding-root-and-for-denominators) gives

~~~math
        m^{-1}\ln |W_{cmk}|
                    \le \big(k\ln2-(ck-2)H\big)_++O(1),
~~~

since irreducibility makes the surviving invariant space either zero or the whole space. Now $(ck-2)H-ckh_k\ge(ck-4)h_k$, which is more than enough for (11). This additional subtraction grows in the vanishing case, but can remain sublinear in $k$.
