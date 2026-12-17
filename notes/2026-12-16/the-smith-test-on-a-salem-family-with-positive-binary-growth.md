# Cyclotomic Smith layers on a Salem family with positive binary growth

Let $Q=T^3-T-1$, $Q^*=1-T^2-T^3$, and $F_h=T^hQ-Q^*$ for even $h\ge8$. Let $P_h$ be the minimal polynomial of the exterior root $\lambda_h$ and put $d=\deg P_h$. For these irreducible reciprocal units, the normalized mass of all thick cyclotomic Smith layers tends to zero. The same holds when the better of the Smith and residual multiplicity estimates is chosen independently at every prime and order. Yet the measures $M(P_h)=\lambda_h$ increase from Lehmer's number $\tau$ to the plastic number $\theta>1$. An explicit regime of the original prime-cycle problem has binary growth exponent tending to $\ln\theta$ on this family.

## Degrees and powers

The exterior-root argument gives a unique exterior root, its reciprocal, and otherwise roots on the circle. The other irreducible factors are cyclotomic. No quotient of distinct roots of $P_h$ is torsion, since a Galois automorphism can send the numerator to the unique dominant root. Consequently $[\mathbb Q(\lambda_h^k):\mathbb Q]=d$ for every $k\ge1$. Every proper subfield norm of $\lambda_h$ equals one. [Salem factor, its limiting root and the subfield norm](the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md#a-salem-family-with-quadratic-lower-bounds-on-every-local-level)

Write $[a\bmod b]$ for the indicator of $h\equiv a\pmod b$. The exact degree is

~~~math
 d=h+2-2[1\bmod3]-4[2\bmod5]-4[4\bmod12]-8[6\bmod30].       \tag{1}
~~~

Indeed, put $R=Q^*/Q$. A primitive torsion root $z$ of order $t$ satisfies $z^h=R(z)$. If $t$ is odd, $z^2$ is conjugate to $z$. If $t\equiv2\pmod4$, $-z^2$ is conjugate to $z$. If $4\mid t$, $-z$ is conjugate to $z$. Evenness of $h$ therefore gives, in the three cases, $R(z^2)=R(z)^2$, $R(-z^2)=R(z)^2$, and $R(-z)=R(z)$. The numerators after clearing the displayed powers of $Q$ are respectively

~~~math
 -2\Phi_1^3\Phi_2\Phi_3^2\Phi_5,\qquad
 2\Phi_{12}\Phi_{30},\qquad -2T\Phi_{12}.
~~~

The table gives $a$ for which $R(z)=z^a$, computed in $\mathbb Q[T]/(\Phi_t)$. The last column is the average of $zR'(z)/R(z)$ over primitive $z$. It can be checked by reducing $T((Q^*)'Q-Q'Q^*)/(QQ^*)$ in the same ring and taking the normalized trace. A repeated root would require $h=zR'(z)/R(z)$ at every conjugate and thus $h$ equal to the last column.

| $t$ | $a\bmod t$ | Normalized trace |
| --- | --- | --- |
| $1$ | $0$ | $7$ |
| $3$ | $1$ | $-2$ |
| $5$ | $2$ | $-11/2$ |
| $12$ | $4$ | $-2$ |
| $30$ | $6$ | $-3/2$ |

The cyclotomic factors in the table are therefore simple for $h\ge8$. Subtracting their degrees from $h+3$ proves (1). The same torsion orders and exponents occur in the earlier calculation for both parities. [Torsion orders for the plastic seed](../2026-12-15/equal-degree-subset-sum-series-with-opposite-square-root-tests.md)

## Summing all orders, characteristics and depths

For $\ell\nmid t$ put $m=\varphi(t)$. At each primitive $t$th root use either its multiplicity in $P_h\bmod\ell$, or $v_\ell(P_h(\zeta))$ at its unramified torsion lift, normalized by $v_\ell(\ell)=1$. Write $s_j$ for the number of these $m$ entries at least $j$. Both lists have the same $s_1$. For $0<\eta\le1$ let $W$ be $d^{-1}$ times the sum over $(\ell,t)$ of $\ln\ell$ times the larger of the two sums $\sum_{j:s_j\ge\eta m}s_j^2/m$. For any $s\ge2$ distinct positive integer widths write $q_t$ for the number coprime to $t$, and $F_t(u)=\tfrac12\max(0,q_t^2u^2/m-q_tu)$. Define $B$ analogously by summing $F_t(s_j)$ at all depths, without the division by $d$. This dominates the Smith-only finite certificate. [Layer mass and the finite determinant certificate](modular-products-at-several-primes-and-the-first-drop.md#all-smith-layers-at-primitive-roots-of-unity)

With absolute implied constants, uniformly in $h,\eta,s$ and the choice of widths,

~~~math
 W\ll\frac{\eta^{-3}+\ln(2d)}{d},\qquad
 B\ll s^5+s^2\ln(2d).                                             \tag{2}
~~~

In particular $W\to0$ for every admissible thickness $\eta\to0$ with $\eta\ln d/\ln\ln d\to\infty$. There is an absolute $c_0>0$ such that, uniformly for $2\le s\le c_0(d\ln d)^{1/4}$ and sufficiently large $d$, the numerator $B-\tfrac12ds\ln(ds)$ of the finite certificate is negative. These conclusions hold although (1) supplies arbitrarily large degrees and every width preserves the degree.

To prove (2), there are at most $C\sqrt t$ distinct residual roots of $P_h$ of order $t$ for an absolute $C$. The proof counts the images of $T^iR^j$ in the algebra on the common roots with $T^t-1$, using $R(T)=T^h$ there. Also every residual root has multiplicity at most seven. Indeed $TQF_h'-(hQ+TQ')F_h$ has degree at most six and is nonzero in every characteristic. [Proof of both residual estimates, equation (7)](the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md#a-salem-family-with-quadratic-lower-bounds-on-every-local-level)

Put $D_t=|\operatorname{Res}(P_h,\Phi_t)|$. The Smith layers sum to $v_\ell(D_t)$ before squaring, and the residual layers sum to at most $7s_1\le7v_\ell(D_t)$. Thus even the larger contribution to $\sum_j s_j^2/m$ is at most $7(s_1/m)v_\ell(D_t)$. If $\Phi_t\nmid F_h$, then $D_t$ divides $|\operatorname{Res}(F_h,\Phi_t)|\le6^m$ by the coefficient sum of $F_h$. At an exceptional $t$ in the table, simplicity gives $P_h(z)\mid F_h'(z)$ in $\mathbb Z[z]$ for each primitive root, and $0<|F_h'(z)|\le6(h+3)$. Hence $\ln D_t\le m\ln(6(h+3))$ there. This allows all characteristics and depths to be summed before any estimate on the orders.

For $A\ge1$, only orders with $\varphi(t)\le CA\sqrt t$ can contribute when the required layer size is at least $m/A$. Their total weight satisfies

~~~math
 \sum_{\varphi(t)\le CA\sqrt t}\sqrt t\ll A^3.                      \tag{3}
~~~

Indeed $\sum_{t\le X}(t/\varphi(t))^4\ll X$. Expand $(t/\varphi(t))^4=\prod_{p\mid t}(1+b_p)$ with $b_p=(1-1/p)^{-4}-1$. Summing over squarefree divisors gives the upper bound $X\prod_p(1+b_p/p)$, finite since $b_p=O(1/p)$. For $T\le t<2T$ the sum in (3) is therefore $O(T^{3/2}\min(1,A^4/T^2))$. Sum the dyads below and above $T=A^2$ to obtain (3).

At nonexceptional orders the factor $s_1/m$ and $\ln D_t\le m\ln6$ bound the per-order contribution to $dW$ by $O(\sqrt t)$. Apply (3) at $A=1/\eta$. The five possible exceptional orders contribute $O(\ln(2d))$ by (1). For $B$, positivity requires $s_j>m/q_t\ge m/s$, and $F_t(s_j)\le s^2s_j^2/(2m)$. Apply the same estimate at $A=s$ and multiply by $s^2/2$. This proves (2) and the claim about its numerator.

## Positive growth in the original prime cycle

Let $n=\lceil\log_2p\rceil$, let $P_h(x)=0$ in $\mathbb F_p$, and let $Y_n(x)$ count the distinct sums $\sum_{i=0}^{n-1}a_ix^i$ with $a_i\in\{0,1\}$. At every such root, regardless of its order, one has

~~~math
 d\ln n+(n-1)\ln\lambda_h<\ln p
 \quad\Longrightarrow\quad
 Y_n(x)\ge 1+\frac{\lambda_h^n-1}{\lambda_h-1}\ge\lambda_h^n.     \tag{4}
~~~

Indeed a nonzero difference of two native endpoints has nonzero integer norm of magnitude at most $n^d\lambda_h^{n-1}$ by the conjugate bounds. A new coincidence modulo $p$ would make this norm divisible by $p$. At the native real base $1<\lambda_h<2$, successive sorted binary endpoints have gap at most one. Inductively the next endpoint set is the union of the current set and its translate by $\lambda_h^j$, and $\lambda_h^j\le 1+\sum_{i<j}\lambda_h^i$ ensures that the two ranges overlap or leave a gap of at most one. The endpoints run from zero to $(\lambda_h^n-1)/(\lambda_h-1)$, proving (4).

If $h\to\infty$ with $h=o(n/\ln n)$ then (4) applies for all sufficiently large $n$ and $\ln Y_n(x)/n\to\ln\theta$. For the upper bound use native norm packing, which gives $Y_n(x)\le(1+2n)^d\lambda_h^{n-1}$. More generally (4) applies when $\limsup d\ln n/n<\ln(2/\theta)$. At larger widths of the defining relation, the earlier inverse estimate gives $Y_n(x)>e^{n/55}$ whenever $8\le h\le34n$ and $\operatorname{ord}_p(x)\ge n$, even at scalar roots of cyclotomic factors of $F_h$. [Native norm packing](../2026-12-15/how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap) · [The all-prime bound, equation (8)](the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md#a-salem-family-with-quadratic-lower-bounds-on-every-local-level)

## A positive exponent through polynomial relation lengths

Fix $0<b<1/2$ and $\log_2\theta<\gamma<1/2$. On a set of primes of relative density one the following holds for **all** even $8\le h\le p^b$ and all $x\in\mathbb F_p^\times$ with $F_h(x)=0$ and $\operatorname{ord}_p(x)\ge n$:

~~~math
 Y_n(x)\ge\lambda_h^{n-1},\qquad
 d>\gamma\log_2p\quad\Longrightarrow\quad Y_n(x)>p^\gamma.          \tag{5}
~~~

In particular the first estimate gives a limiting lower exponent at least $\ln\theta$ whenever $h\to\infty$ in this range. Since (1) gives $d=h+O(1)$, the second gives any exponent below $1/2$ in base $p$ when $h\ge n/2$ and $p$ is sufficiently large on the corresponding set. Uniformity here concerns both the multiplier and the relation length.

To prove (5), consider a dyad $X<p\le2X$ with $X$ a power of two. Remove first the primes in the fixed-exponent inverse at $\gamma$, with floor width $N=\lfloor\log_2p\rfloor=n-1$. At every retained multiplier of order greater than $(\log_2 p)^2$ with $Y_N(x)\le p^\gamma$, this gives a monic irreducible nontorsion unit label $P$ of degree below $N$ and bounded measure (with bound depending on $\gamma$). It vanishes at $x$ and its native width-$N$ binary partition equals the modular partition. There are $X^{o(1)}$ possible labels on the dyad. The inverse removes at most $X^{2\gamma+o(1)}$ primes. [Fixed-exponent inverse, catalogue and exact binary partition](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group)

Further remove the prime divisors in the dyad of the nonzero $\operatorname{Res}(P,F_h)$, over all labels and all even $8\le h\le(2X)^b$. The absolute log norm is at most $(\deg P)\ln6+(h+3)\ln M(P)=O_\gamma(\ln X+h)$. Counting divisors at least $X$ gives at most $X^{2b+o(1)}$ additional primes. For intermediate orders do the same with all $\Phi_r$ for $\log_2 X\le r\le(\log_2(2X))^2$. These resultants are nonzero once $\log_2 X>30$, by the torsion orders in (1), and each has log magnitude at most $\varphi(r)\ln6$. These exclusions cost at most $X^{b+o(1)}$ more primes. Since $2b,2\gamma<1$, their union has relative density zero.

At a remaining prime an eligible root has order above $(\log_2p)^2$. If $Y_n(x)\le p^\gamma$, its label must divide $F_h$ in characteristic zero, hence equals $P_h$. The exact floor-width partition gives $Y_n(x)\ge Y_N(\lambda_h)\ge\lambda_h^N$ by the real gap argument. It also gives $Y_n(x)\ge2^d$ by linear independence of the first $d$ powers, as $d<N$. If $Y_n(x)>p^\gamma$, the first bound follows directly from $\lambda_h<\theta<2^\gamma$. This proves (5). A comparable lower bound without the relation $F_h(x)=0$, or a Smith mass estimate on genuine first-drop candidates, remains open.
