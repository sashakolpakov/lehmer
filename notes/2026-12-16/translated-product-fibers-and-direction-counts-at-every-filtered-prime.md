# Translated product fibers and direction counts at every filtered prime

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, $b=\lfloor\log_2 n\rfloor$, and $S_m(x)$ the set of ordinary subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. Assume $\operatorname{ord}_p(x)\ge n$ and $|S_b(x)|\le e^{b/4}$. Write $S=S_n(x)$, $Y=|S|$, and $g=(\ln Y)/n$.

Fix $0<\epsilon<1$. At every sufficiently large filtered prime and multiplier with marked unit of log measure $H\le(1-\epsilon)(\ln2)/4$, there is an absolute constant $C$ such that
~~~math
 \max_{a,c\in\mathbb F_p,\,t\ne0}
       |\{(z,w)\in S^2:(z-a)(w-c)=t\}|\le Y^{C/\ln n}.               \tag{1}
~~~
The threshold for the prime may depend on $\epsilon$. In particular for every fixed $\eta>0$, if any nonzero translated product has at least $Y^\eta$ representations, then along any sequence of these filtered inputs with $p\to\infty$,
~~~math
 \liminf H\ge(\ln2)/4,\qquad
 \liminf g\ge I((\ln2)/4)\ge (1-1/\sqrt2)/2.
~~~
Here $I$ is the increasing function in the short-prefix theorem recalled below. The same implication holds if for any centers $|(S-a)(S-c)|\le Y^{2-\eta}$. At most $2Y$ pairs give zero, so one nonzero product then has at least $Y^\eta(1-2/Y)$ representations. The previous translated-product bound treats all eligible multipliers on a density-one set of primes. Equation (1) uses the short-prefix assumption and has the stated uniform rate at each prime. [Translated-product theorem](products-after-arbitrary-translations-of-ordinary-binary-sums.md)

## Native equation for all points on one modular hyperbola

On these inputs the short-prefix theorem gives an algebraic unit $\alpha$ of degree $d<b$, specializing to $x$, with $H=\ln M(\alpha)\le (\ln2)/2$. The native and modular partitions of the binary words agree through width $n$. It gives $g\ge I(H)\ge(1-e^{-2H})/2$, where $I(H)=((1+v)\ln(1+v)+(1-v)\ln(1-v))/2$ for $v=\sqrt{1-e^{-2H}}$. Hence $H\ll g$ and $g\gg(\ln(3b))^{-3}$ by the degree-height bound. [Short-prefix theorem](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies)

Identify the endpoint values with their native lifts in the number field $K=\mathbb Q(\alpha)$. At an embedding $\sigma$ they have absolute values at most $n\max(1,|\sigma\alpha|)^{n-1}$. Suppose at least three pairs occur on the specified hyperbola. Any three rows $(1,z,w)$ form an invertible matrix modulo $p$, since the nondegenerate hyperbola meets a line in at most two points. Every four-row determinant with columns $1,z,w,zw$ vanishes modulo $p$. If nonzero in $K$, its norm is divisible by $p$, yet its log absolute norm is bounded by
~~~math
     d\ln(24 n^4)+4(n-1)H < \ln p
~~~
for large $p$ by $d<b$ and the margin in (1). Every such determinant therefore vanishes over $K$. Fix three rows and solve by Cramer's rule for one native equation $zw=A w+C' z+E$ satisfied by all the lifted pairs. With $D$ the determinant of the three rows in the chosen column order, write $A=D_A/D$, $C'=D_C/D$ and $E=D_E/D$. Thus
~~~math
     (Dz-D_A)(Dw-D_C)=T,\qquad T=D_E D+D_A D_C .
~~~
The two factors and $T$ belong to $\mathbb Z[\alpha]$, and $T$ is nonzero since it specializes to $D^2t\ne0$. Every first coordinate gives a distinct algebraic integer dividing $T$ in the full ring of integers.

Each of $D,D_A,D_C,D_E,T,Dz-D_A,Dw-D_C$ is a bounded sum of bounded-degree monomials in native endpoints, with absolute bounds on the number of terms, their degrees and their coefficients. Summing the positive logarithms of the absolute values over embeddings of any of these quantities gives $O(d\ln(2n)+nH)=O(\ln Y)$. Here $d\ln(2n)=o(\ln Y)$ by the lower bound on $g$. For any nonzero one of these integral quantities, the absolute norm is at least one. Consequently the negative logarithms at each embedding also have magnitude at most $O(\ln Y)$.

## How many divisors can supply the first coordinate?

Put $L=\ln|N_{K/\mathbb Q}T|=O(\ln Y)$. There are at most $d\sqrt n$ prime ideals of norm at most $\sqrt n$, since each lies above a rational prime at most $\sqrt n$ and at most $d$ ideals lie above a prime. The exponent in $(T)$ at each prime ideal is at most $L/\ln 2$. Hence the log number of ideal divisor choices at all small prime ideals is $O(d\sqrt n\ln(2n))$. On the other prime ideals the exponents sum to at most $2L/\ln n$. The bound $a+1\le 2^a$ then gives
~~~math
      \ln\#\{\mathfrak a:\mathfrak a\mid(T)\}
               \ll d\sqrt n\ln(2n)+L/\ln n \ll (\ln Y)/\ln n .
~~~
This also allows $T$ to be a unit.

All generators of one principal divisor ideal differ by units. In the present application the log vectors $(\ln |\sigma(Dz-D_A)|)_\sigma$ lie in a cube of side $O(\ln Y)$. Distinct such vectors differ by the log vector of a nontorsion unit $u$. For $e=[\mathbb Q(u):\mathbb Q]\le d$, the sup norm of that difference is at least $\ln M(u)/e\gg1/[d(\ln(3d))^3]$, by the degree-height inequality. Subdividing the cube gives at most $\exp(O(d\ln(2n)))$ different vectors. Equal vectors differ only by torsion, by Kronecker's theorem. The number of roots of unity in a degree-$d$ field is at most $2d^2$, since their group is cyclic of order $r$ and $\varphi(r)^2\ge r/2$. These bounds combined with the ideal estimate prove (1). [Degree-height inequality](https://arxiv.org/abs/1211.3110)

## The estimate above the determinant threshold

For the entire range of marked measures put $I_{\max}$ equal to the maximum on the left in (1). At every sufficiently large filtered pair,
~~~math
 \ln(2+I_{\max})\le (2(n-1)H-\tfrac12\ln p)_+
                                +O((\ln Y)/\ln n).                    \tag{2}
~~~
Thus a nonzero product fiber with at least $Y^\eta$ pairs for fixed $\eta>0$ forces $4H-2\eta g\ge\ln2-o(1)$. This also follows from a product-set size at most $Y^{2-\eta}$ using the same count of pairs with nonzero product.

To prove (2), take $s\ge0$ and partition the embedding box for an endpoint into coordinate intervals of length $n\max(1,|\sigma\alpha|)^{n-1}e^{-s/d}$ in each real coordinate, using two for each complex pair. This takes at most $\exp(s+O(d))$ cells per endpoint. In a fixed product of two cells translate every $z$ and every $w$ by their respective coordinates at one common reference pair. This leaves the four-row determinant unchanged, since replacing $z,w$ by $z-z_0,w-w_0$ is a determinant-one transformation of the columns $1,z,w,zw$. In its expansion each monomial has degree two in each of the two coordinates. It follows that its log absolute norm, if nonzero, is at most
~~~math
              4(n-1)H+d\ln(Cn^4)-4s
~~~
with an absolute $C$. Taking $s=((n-1)H-(\ln p)/4)_++d\ln(C'n)$ for sufficiently large absolute $C'$ makes this strictly below $\ln p$. All the determinants on a modular hyperbola inside this product of cells therefore vanish natively. Within each cell product with at least three matched pairs apply Cramer's rule to the original endpoints and use the divisor bound above. It gives $\exp(O((\ln Y)/\ln n))$ first coordinates per cell product, uniformly in its choice. The number of cell products is at most $\exp(2s+O(d))$, proving (2). For the stated consequence divide the bound by $n$; the fixed positive fraction $\eta$ first forces the positive branch eventually because the error is $o(\ln Y)$.

## Counting all the slopes of digit differences

The same short-prefix condition gives a formula for the size of the direction set at any width. For $q=b$ put $A_m=q S_m(x)$, the sum of $q$ copies, and let $R_m$ consist of all ratios of two nonzero elements of $A_m-A_m$. Uniformly for every $1\le m\le n^2$,
~~~math
    \ln |R_m|=\min(\ln p,2mH)+O(d\ln(2qm)).
                                                                    \tag{3}
~~~
In fact $R_m=\mathbb F_p^\times$ for $m\ge m_0=\lceil(\ln p)/(2H)\rceil$. For all smaller $m$, the lower bound has error at most $\ln 2$.

Indeed the signed polynomial relation of width $b$ gives $|q S_m(\alpha)|\ge e^{mH}$ at every width. Through $m_0$ reduction preserves all distinct native endpoints, by the norm bound $(qm_0)^d e^{(m_0-1)H}<p$. The degree-height bound implies $m_0<n^2$ for large $p$. At or beyond $m_0$ the endpoint set has more than $\sqrt p$ elements, so $z+u w$ takes the same value on distinct endpoint pairs for every $u\ne0$, giving all slopes. At smaller widths with $|A_m|^2<p$, the Cartesian direction theorem gives at least $|A_m|^2-|A_m|+2$ directions of the grid $A_m^2$. Omitting the vertical and horizontal directions leaves at least $|A_m|^2/2$. When $|A_m|^2>p$ full coverage again suffices. For the upper bound the difference set lifts from signed coefficient vectors in $[-q,q]^m$. The embedding box and norm separation give at most $(10qm)^d e^{(m-1)H}$ native values. Squaring this and applying the field-size bound proves (3). [Digit estimate and protected width](the-first-slope-between-two-adjacent-blocks-of-cyclic-powers.md#the-collision-width) · [Di Benedetto, Solymosi and White, Theorem 1](https://arxiv.org/abs/2001.06994)

Fix $0<\lambda\le1/4$. A lower bound $H\ge\lambda$ for all nontorsion units is equivalent to requiring $|R_m|\ge p^{1-o(1)}$ uniformly at $m=\lceil(\ln p)/(2\lambda)\rceil$ for filtered inputs on a set of primes of relative density one. In the forward direction there is full coverage. Conversely a single fixed unit of log measure $H_0<\lambda$ supplies eligible, filtered reducing roots at a positive density of primes. The signed difference box for that fixed source alone gives $|R_m|\le p^{H_0/\lambda+o(1)}$ on them. This direction-count estimate thereby gives a test permitting a subpower loss in the proportion of represented slopes. Its uniform lower bound at a fixed positive threshold remains open. [Split-prime witnesses](the-first-slope-between-two-adjacent-blocks-of-cyclic-powers.md#one-width-for-every-fixed-target)
