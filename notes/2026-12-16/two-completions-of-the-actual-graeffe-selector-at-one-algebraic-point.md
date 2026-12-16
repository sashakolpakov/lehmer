# Two completions of the actual Graeffe selector at one algebraic point

Let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units. Here $P^{[m]}$ raises each root to its $m$th power with multiplicity. For a set $S$ of selected positive integers and a prime $r$, put

~~~math
 F_r(q)=\prod_{\substack{m\in S\\r\nmid m}}\prod_{j\ge0}(1-q^{m r^j}),
 \qquad \Phi(q)=\prod_{n\ge1}(1-q^n).
~~~

The arithmetic alternatives for the following two selectors give two different applications.

* Fix $0<\lambda\le\log2$. Select $m$ when $(\log G_m)/m\ge\lambda$. If $h=\inf_P\log M(P)\ge\lambda$, every positive integer is selected and $F_2=F_3=\Phi$. If $h<\lambda$, a competitor of log measure below $\lambda$ excludes every sufficiently large index, while $1$ is selected. [Score bounds and the finite transition interval](integrability-of-the-tripling-error-of-the-unthresholded-graeffe-scores.md#the-two-sided-estimate)
* For the degree-ten benchmark, select $m$ when $(G_{64m^6}/1024)\bmod2=1$. If the benchmark always wins at the dyadic widths $64\cdot2^j$, the selector consists of all positive integers prime to $31$. Unique factorization of the exponent then gives $F_2=F_3=\Phi(q)/\Phi(q^{31})$ and $F_{31}=\Phi(q)$. After a strict dyadic drop the selector is finite and contains $1$. [Score parity and persistence after a first drop](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md)

For either selector, consider just the two numbers $F_2(1/2)$ and $F_3(1/2)$. In the full case specified above they are equal. In the finite case **they are algebraically independent over $\overline{\mathbb Q}$**. Consequently any nonzero polynomial relation with algebraic coefficients between these two values would prove the selected threshold or exclude a benchmark drop, respectively. The same dichotomy holds at every nonzero algebraic $q$ in the open unit disk.

## Specialization of the two equations

Each exponent occurs at most once in each product. Both products converge locally uniformly and are nonzero on $|q|<1$, with constant coefficient one and integer power series coefficients. For finite $S$ put $B_r(q)=\prod_{m\in S,\,r\nmid m}(1-q^m)$. Then

~~~math
                         F_r(q)=B_r(q)F_r(q^r).
~~~

This is a linear functional equation with polynomial coefficients. The factor $m=1$ is present for both bases. At $q=e^{-t}$, the first $J$ factors with exponents $1,r,\ldots,r^{J-1}$ bound the whole real product above by $r^{J(J-1)/2}t^J$ for each fixed $J$. Hence $F_r$ vanishes faster than every power at $q=1$ and cannot be rational. By Adamczewski, Dreyfus and Hardouin's rationality-or-hypertranscendence theorem, $F_r$ satisfies no algebraic differential equation over $\mathbb C(q)$ in this case. [Adamczewski, Dreyfus and Hardouin, Theorem 1.2 and its Mahler specialization](https://arxiv.org/pdf/1910.01874#page=5)

For an algebraic seed $0<|\alpha|<1$, none of $\alpha,\alpha^r,\alpha^{r^2},\ldots$ is a zero or pole of $B_r$ or its inverse, since the zeros are roots of unity. The scalar system is regular at $\alpha$. Nishioka's theorem therefore implies that $F_r(\alpha)$ is transcendental. The two functional equations have multiplicatively independent integer bases $2$ and $3$. Theorem 1.1(ii) of Adamczewski and Faverjon now gives algebraic independence of their values, even at the same $\alpha$. Their Theorem 2.4 also gives algebraic independence of $F_2(q),F_3(q)$ over $\overline{\mathbb Q}(q)$. [Nishioka's theorem with the regularity condition](https://www.numdam.org/item/10.5802/crmath.458.pdf#page=3) · [Adamczewski and Faverjon, Theorems 1.1 and 2.4](https://adamczewski.perso.math.cnrs.fr/MahlerFiniteAutomata_Final.pdf#page=3)

## A modular differential identity at one point

Use $F=F_2$ for the threshold selector and $F=F_{31}$ for the benchmark parity selector. Thus in the respective full cases $F=\Phi$. Put $D=q\,d/dq$ and

~~~math
 E=1+24\frac{DF}{F},\qquad
 \mathcal C=2D^3E-2E\,D^2E+3(DE)^2 .
~~~

In the full case $q^{1/24}F$ is the Dedekind eta function, $E=E_2$, and $\mathcal C$ vanishes identically by the Ramanujan differential identities for $E_2,E_4,E_6$. In the finite case $\mathcal C(\alpha)\ne0$ at **every** nonzero algebraic $|\alpha|<1$. Thus the single explicit identity $\mathcal C(1/2)=0$ would already suffice. [Euler product for eta](https://dlmf.nist.gov/27.14.E12) · [Ramanujan's equations and the Chazy equation](https://webdoc.sub.gwdg.de/ebook/serien/e/MPI_Math_Nat/preprint2007_87.pdf#page=6)

Indeed hypertranscendence in the finite case gives algebraic independence of $F,DF,\ldots,D^4F$ as functions. Applying $D^j$ to $F(q)=B_r(q)F(q^r)$ gives a triangular system for these five functions. Its diagonal entries in order are $r^jB_r(q)$ for $0\le j\le4$ because $D(F(q^r))=r(DF)(q^r)$. The entries are polynomials and the matrix is invertible along the entire orbit of $\alpha$. Nishioka's theorem now gives algebraic independence of the five values at $\alpha$. The expression for $\mathcal C$ in those values is a rational function over $\mathbb Q$, whose coefficient of $D^4F$ is $48/F$. Its denominator is nonzero throughout the disk. For every $\beta\in\overline{\mathbb Q}$, the expression $\mathcal C-\beta$ still depends on $D^4F$, so $\mathcal C(\alpha)$ is transcendental.

The formal defect also locates the first omitted index in the chosen base. Let $M$ be the first missing positive integer prime to $r$, for $r=2$ or $31$ respectively. In the finite case $M\ge2$ and $F/\Phi=1+q^M+O(q^{M+1})$. Thus $E-E_2=24M q^M+O(q^{M+1})$. Since $E_2(0)=1$ and its positive derivatives have zero constant term, linearizing the displayed expression at this first differing order gives

~~~math
                 \mathcal C(q)=48M^3(M-1)q^M+O(q^{M+1}).
~~~

## Sign on the real interval

For any Euler subproduct containing $1-q$ and missing a first exponent $M$, its defect satisfies

~~~math
 \mathcal C(q)\ \ge\ 24 M^3(M-1)q^M\quad(0<q\le1/100).
~~~

Indeed let $\delta=E-E_2$. Logarithmic differentiation gives $\delta=24\sum_{d\ {\rm omitted}}d q^d/(1-q^d)$. It and its derivatives with respect to $D$ have nonnegative coefficients and begin at exponent $M\ge2$. Subtracting the Chazy identity for $E_2$ gives

~~~math
 \frac{\mathcal C}{2}
 =(D^3-D^2)\delta +(1-E)D^2\delta
 -\delta D^2E_2+3(DE_2)D\delta+\tfrac32(D\delta)^2 .
~~~

Here $1-E\ge0$ and $D^2E_2\le0$ on $(0,1)$. Also $D^3\delta\ge M D^2\delta$ and $D\delta\le D^2\delta/M$. Since the divisor sum $\sigma_1(n)\le n^2$,

~~~math
 |DE_2(q)|\le 24\sum_{n\ge1} n^3 q^n
 =\frac{24q(1+4q+q^2)}{(1-q)^4}<\frac13\qquad(0<q\le1/100).
~~~

It follows that $\mathcal C/2\ge(M-1-1/M)D^2\delta\ge (M-1)D^2\delta/2$. The leading term $24M^3q^M$ of $D^2\delta$ proves the claim.

For the finite selectors there is a sign change. Let $b$ be the number of selected $m$ prime to the chosen $r$, put $L=b\log(1/t)/\log r$, and write $q=e^{-t}$. As $t\downarrow0$,

~~~math
        t^4\mathcal C(e^{-t})=-576 L^2+O_{S,r}(L).
~~~

For $0\le k\le3$ put $H_k(u)=u^{k+1}\sum_{a\ge1}a^k e^{-au}$. Differentiating $(e^u-1)^{-1}$ gives $H_k(u)=k!+O_k(u)$ at zero, while $H_k$ decays exponentially at infinity. The Euler factor at exponent $m r^j$ contributes $-24H_k(mr^jt)$ to $t^{k+1}D^k(E-1)$. For fixed $m$, split at $mr^jt=1$. The first part has $\log(1/t)/\log r+O_{m,r}(1)$ terms and bounded total error by geometric summation. The second part is bounded by exponential decay. Summing over the $b$ selected indices gives $t^{k+1} D^kE=-24k!L+O_{S,r}(1)$ for $0\le k\le3$. Substitution gives the stated sign. Consequently in the finite case $\mathcal C$ has a zero in $(1/100,1)$ and every such zero is transcendental.

An upper bound $\mathcal C(1/100)\le0$ from the unrestricted arithmetic minima would prove the selected positive threshold or rule out the first benchmark drop, according to the selector. The small-argument estimate shows which sign an independent arithmetic argument must supply.
