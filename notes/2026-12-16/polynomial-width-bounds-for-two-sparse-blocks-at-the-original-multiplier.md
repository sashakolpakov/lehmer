# Polynomial width bounds for two sparse blocks at the original multiplier

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Write $Y_n$ for the number of ordinary binary subset sums of its first $n$ powers and $g=(\ln Y_n)/n$. Let $F$ be a nonzero signed Laurent polynomial (nonzero coefficients $\pm1$) with $F(x)=0$. Suppose its support lies in two intervals of $k$ consecutive exponents, and one interval contains at most $s$ occupied sites, for $s=3$ or $s=4$. Choose $0<\epsilon<\ln 2$. At every sufficiently large eligible prime,

~~~math
 \operatorname{span}F\le (\ln 2-\epsilon)n/g
 \quad\Longrightarrow\quad
 g\ge c_\epsilon k^{-(s-1)} .
~~~

Here $c_\epsilon>0$ is independent of the placement, width and signs. In particular if the span is at most $Cn$, then $Y_n\ge\exp(c_C n/k^{s-1})$ for each fixed $C>0$. The exponents on the right refer to sums on the first $n$ sites even when the two intervals lie beyond them. With three occupied sites the estimate applies to the previously exceptional equality between a triple and its reflection. For four sites it applies to signed collisions with as many as eight terms in the balanced case. The general two-interval estimate at width $n$ is $g\ge\exp(-O(k\ln(2k)))$. [Two-interval argument and the general bound](../2026-12-11/what-an-actual-binary-collision-in-two-short-intervals-forces.md) · [Reflected triples](../2026-12-15/when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md)

## The radial separation of sparse signed blocks

Let $A$ be a signed polynomial of degree at most $D\ge1$. If it has at most $s$ nonzero coefficients for $s=3,4$, every nonzero root $z$ off the unit circle satisfies

~~~math
                   |\ln |z||\ge c D^{-(s-1)}
~~~

with an absolute $c>0$. Remove its lowest monomial and normalize the constant coefficient to one. Binomials then have only roots of unity. Write $z=e^{u+i\theta}$ and suppose $D|u|$ is small. Replacing $z$ by $e^{i\theta}$ changes the value of $A$ by $O(D|u|)$, because each coefficient has absolute value one and there are at most four terms. All implied constants in this argument are absolute.

For three terms at exponents $0,a,b$ with $a<b$, let $U,V$ denote the signed phases at the last two positions. Put $t=D|u|$. From $|1+U+V|=O(t)$ we have $|1+U|=1+O(t)$, so $\Re U=-1/2+O(t)$. For sufficiently small $t$, $U$ lies within $O(t)$ of a primitive cube root and $V$ within $O(t)$ of the other. Consequently there are $j,l\in\mathbb Z$ such that $a\theta=j\pi/3+e_1$, $b\theta=l\pi/3+e_2$, with $|e_i|=O(t)$ and the targeted signed phases equal those cube roots. If $D^2|u|$ is sufficiently small, $be_1-ae_2$ is both a multiple of $\pi/3$ and smaller than $\pi/3$ in modulus. It vanishes. Thus $\zeta=e^{i(\theta-e_2/b)}$ solves both phase equations and $A(\zeta)=0$. Write $z=\zeta e^w$ with $w=u+i e_2/b$. Since the original degree can be trimmed to $b$, take $D=b$ in this calculation. Then $|w|=O(|u|)$. The coefficient of $w$ in $A(\zeta e^w)$ has modulus $|a\omega+b\bar\omega|\ge\sqrt3 b/2$, with $\omega$ a primitive cube root. The Taylor remainder is $O(b^2|w|^2)$ when $b|w|\le1$. The only root in the stated neighborhood is $w=0$, contrary to $u\ne0$.

For four terms write the three nonconstant signed phases as $U,V,W$. Again $|1+U+V+W|=O(t)$. The identity

~~~math
       \big|\,|1+U+V|^2-1\,\big|=|1+U|\,|1+V|\,|U+V|
~~~

follows by expanding on the circle. Its left side is $O(t)$ since $|W|=1$. Among the three points $1,U,V$ two have circular separation at most $2\pi/3$, so at least one factor on the right is at least one. Some other factor is therefore $O(\sqrt t)$. This pairs two of the signed phases within $O(\sqrt t)$ of opposition. The full sum gives the same estimate for the remaining pair.

Let $d_i>0$ be the exponent differences within the two pairs, each ordered from its lower to its higher exponent. For some integers $j_i$ with parity prescribed by the signs, $d_i\theta=\pi j_i+e_i$ with $|e_i|=O(\sqrt t)$. Write $d_* =\max(d_1,d_2)$. If $D^3|u|$ is sufficiently small, then $d_1e_2-d_2e_1$ is a multiple of $\pi$ with modulus less than $\pi$. The two errors are proportional to their gaps. Choosing a pair with gap $d_*$, put $\zeta=e^{i(\theta-e_i/d_*)}$ and $w=u+i e_i/d_*$. At $\zeta$ both pairs cancel exactly, and $z=\zeta e^w$ with $Dd_* |w|$ as small as desired by the choice of the absolute constant.

If $d_1=d_2=d'$, the two binomials both have the factor $T^{d'}-\zeta^{d'}$, where $\zeta^{d'}=\pm1$. The other factor is a signed binomial up to a monomial. Every nonzero root is torsion. Otherwise the coefficient of $w$ in $A(\zeta e^w)$ is a sum of terms of moduli $d_1,d_2$ and has modulus at least one. For a pair starting at exponent $a$ with gap $d$, its contribution is a unit scalar times $e^{aw}(e^{dw}-1)$. Subtracting the linear term leaves $O(Dd|w|^2)$ whenever $D|w|\le1$, by the exponential series. The total remainder is $O(Dd_*|w|^2)$. This again excludes a second zero with $u\ne0$ and proves the radial bounds.

### Sharpness for the block polynomials

The radial powers two and three are both attained up to constants. Let $t=1/j$ and set $z=e^{tw}$. For $1+z^j+z^{2j+1}$ the equation becomes $1+e^w+e^{(2+t)w}=0$. At $t=0$ the root $w_0=2\pi i/3$ is simple. With $\omega=e^{w_0}$ the analytic implicit function theorem gives $w'(0)=-w_0\omega^2/(\omega+2\omega^2)$, whose real part is $\pi/(3\sqrt3)$. Thus a zero satisfies $\ln|z|=\pi/(3\sqrt3\,j^2)+O(j^{-3})$.

For $1+z-z^j-z^{j+2}$ use the simple root $w_0=2\pi i$ at $t=0$. The local analytic equation is

~~~math
 w=w_0+\ln(1+e^{tw})-\ln(1+e^{2tw})
   =w_0-tw/2-3t^2w^2/8+O(t^4).
~~~

Substitution gives $w=w_0-tw_0/2+t^2(w_0/4-3w_0^2/8)+O(t^3)$. Hence a zero has $\ln|z|=3\pi^2/(2j^3)+O(j^{-4})$. These examples determine the optimal powers for the radial separation lemma. Sharpness of the finite-field growth exponents would require control of all conjugates of the relevant irreducible factor.

## Lifting the two blocks and using the annulus

It suffices to rule out a sequence of eligible primes with $gk^{s-1}\to0$ under the span hypothesis. Then $g\to0$ and $\ln(2k)=O(\ln(1/g))$. The every-prime inverse estimate gives a nontorsion unit $\alpha$ with minimal polynomial $P$ reducing to zero at $x$, degree $d=O(gn)$ and log measure $H\le(1+o(1))g$. Eventually $P$ is reciprocal by Smyth's bound. Shift the lowest exponent of $F$ to zero. If $P\nmid F$, their nonzero resultant is divisible by $p$, whereas its logarithm is at most $d\ln(2k)+H\operatorname{span}F\le(\ln2-\epsilon+o(1))n<\ln p$. Thus the same signed relation holds at $\alpha$. [Inverse estimate, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

If the intervals overlap, the degree of the trimmed relation is below $2k$. A single nonempty block also gives $d\le k$. Otherwise write the relation as $A(\alpha)=\alpha^m B(\alpha)$ using the two disjoint occupied blocks with their initial monomials removed, so $m>\deg A$ and $A,B$ have nonzero constant terms. If either block vanishes there, $d\le k$. Using the conjugacy $\alpha\mapsto\alpha^{-1}$ gives

~~~math
 A(\alpha)A(\alpha^{-1})=B(\alpha)B(\alpha^{-1}).
~~~

If the two autocorrelations differ as Laurent polynomials this implies $d\le2k$. In every case with $d\le2k$, the degree bound $H\gg 1/d$ for a nontorsion algebraic integer gives $H\gg1/k$, contradicting $gk^{s-1}\to0$. [Dimitrov, Theorem 1](https://arxiv.org/abs/1912.12545)

In the remaining case the constant autocorrelations show that both blocks have the same number of terms, at most $s$. In reduced terms $R=A/B$ has $R(T)R(1/T)=1$. A zero or pole on the unit circle is impossible, since real coefficients give equal orders at a point and its complex conjugate while the product law gives opposite orders. By the radial bound for both blocks, all its zeros and poles have $|\ln|z||\ge 4\delta$ with $\delta=c_0/k^{s-1}$ for an absolute $0<c_0<1/4$. On $|\ln|z||\le\delta$, summing the logarithmic derivatives of its at most $2k$ zeros and poles bounds $|zR'(z)/R(z)|\ll k/\delta$. Indeed the radial gap gives $|z/(z-\rho)|\ll 1/\delta$ for each root or pole $\rho$. Integrating along the radius from the unit circle, where $|R|=1$, yields $|\ln|R(z)||\ll(k/\delta)|\ln|z||$.

If $m$ exceeds the constant in that last bound times $k/\delta$, the equation $z^m=R(z)$ permits no $1<|z|\le e^\delta$. The unit $\alpha$ has an exterior conjugate, so $H>\delta$. For $m\ll k/\delta$, the degree of the nonzero trimmed relation gives $d\ll k^s$. Dobrowolski's bound and bounded-degree finiteness then give $H\gg_s (\ln\ln(8k)/\ln(2k))^3\gg_s k^{-(s-1)}$. Both alternatives contradict the proposed sequence. Finally, for span at most $Cn$ either the span hypothesis holds with $\epsilon=(\ln2)/2$ or $g>(\ln2)/(2C)$. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

These estimates force wider local supports around a slow prescribed multiplier. They leave open exponential growth when neither local pattern occurs.
