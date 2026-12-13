# Which golden radical pairs can share a signed binary return

Let $Q_a(U)=U^2+aU-1$ for $a\in\{-1,1\}$, and put $P_{e,a}(T)=Q_a(T^e)$ for $e\ge1$. A signed polynomial is nonzero and has coefficients in $\{-1,0,1\}$. Write $\varphi=(1+\sqrt5)/2$. For a nontorsion algebraic unit some power of which belongs to $\mathbb Q^{\rm tr}(i)$, the archived classification proves that a signed polynomial can vanish there precisely when its minimal polynomial is one of the $P_{e,a}$. Each $P_{e,a}$ is irreducible. [The exact Fibonacci minimum and the radical decomposition](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-fibonacci-minimum-for-radicals-of-totally-real-and-cm-units.md)

* In a signed polynomial each $P_{e,a}$ has multiplicity at most one. At most one orientation $a$ can occur at each scale $e$.
* No signed polynomial contains both $P_{e,a}$ and $P_{2e,b}$, for any signs $a,b$.
* At any other two distinct scales $e,f$, either orientation at either scale is possible. The shortest common signed multiple has degree exactly $2(e+f)$.

Consequently two binary endpoint readouts in this radical class jointly distinguish every word at every width if either is individually injective, if their golden scales coincide with opposite orientations, or if one scale is twice the other. These cases exhaust joint injectivity. Two roots of the same $P_{e,a}$ have its three-term return. For all other pairs the explicit common return below gives the exact first collision width.

## The second largest modulus

If $W$ is signed, divide by any initial monomial, normalize its leading coefficient, and reverse to a polynomial $f$ with $f(0)=1$. If two roots of $W$ have moduli at least $R$, counted with multiplicity, Jensen’s formula and Parseval at $\rho=\sqrt{2/3}$ give

$$\rho^2 R^2\le \exp\!\left(\int_0^{2\pi}\ln|f(\rho e^{it})|\,\frac{dt}{2\pi}\right)\le\left(\sum_{j\ge0}|f_j|^2\rho^{2j}\right)^{1/2}< (1-\rho^2)^{-1/2}.$$

In the first inequality the two reciprocal roots individually contribute at least $\ln(\rho R)$ when it is positive, and the inequality is trivial otherwise. Hence $R<(27/4)^{1/4}<\varphi$. This immediately classifies twists of the two radii appearing in the archive. Every nonreal twist $\varphi\zeta$ has its complex conjugate as a second distinct root of the same modulus. At the real twists $\pm\varphi$ the displayed quadratic gives a signed return. For $r=\sqrt{2+\sqrt3}=(1+\sqrt3)/\sqrt2>\varphi$ the nonreal twists are excluded in the same way. At a real twist the automorphism of $\mathbb Q(\sqrt2,\sqrt3)$ negating $\sqrt2$ and fixing $\sqrt3$ supplies the second root of modulus $r$. This uses no trigonometric estimates on the twist orders.

Suppose now that $P_{e,a}^2$ divides $W$. Decompose $W=\sum_{j<e}T^j W_j(T^e)$, with signed or zero $W_j$. The free basis $1,T,\ldots,T^{e-1}$ over $\mathbb Z[T^e]$ shows that $Q_a^2$ divides every $W_j$. At least one is nonzero and would have a repeated root of modulus $\varphi$, which is impossible. In the same way both orientations at scale $e$ force every $W_j$ to be divisible by both $Q_+$ and $Q_-$, giving separate roots $\varphi$ and $-\varphi$.

## Two adjacent scales in one word

Reduce modulo residue classes of sites modulo $e$ as just above. A simultaneous return at scales $e,2e$ would supply a nonzero signed polynomial divisible by $Q_a(T)$ and $Q_b(T^2)$. The change $T\mapsto-T$ exchanges the first sign and preserves the second. Reversing the whole polynomial exchanges both signs, up to irrelevant overall signs and initial monomials. It suffices to exclude $Q_-(T)=T^2-T-1$ and $Q_-(T^2)$.

A signed word read from its top degree returns to zero at $\varphi$ by the update $v\mapsto\varphi v+d$, starting at zero, where $d$ is the next digit. Along a finite return each nonzero prefix state satisfies $|v|<1/(\varphi-1)=\varphi$, since the remaining normalized digits must cancel it. Set $u=\varphi-1$. The possible states reached from zero are $0,\pm1,\pm u$. From $1$ the only allowed digit is $-1$, giving $u$. From $u$ the allowed digits $-1,0$ give $0,1$. The negative states use the negated digits and successors. These rules follow immediately from $\varphi u=1$.

The factor $Q_-(T^2)$ requires the two alternating lanes of digits to return separately at $\varphi$, again by the free basis $1,T$ over $\mathbb Z[T^2]$. Start with leading digit $+1$, label its lane even, and track the states of the full word, the even lane and the odd lane in that order. One may append zeros to any finite return. The rules force the following table.

| Digit | Full state | Even lane | Odd lane |
|---|---|---|---|
| $+1$ | $1$ | $1$ | $0$ |
| $-1$ | $u$ | $1$ | $-1$ |
| $-1$ | $0$ | $u$ | $-1$ |
| $+1$ | $1$ | $u$ | $-u$ |
| $-1$ | $u$ | $0$ | $-u$ |
| $0$ | $1$ | $0$ | $-1$ |
| $-1$ | $u$ | $-1$ | $-1$ |

The next digit in the full word must be $-1$ or $0$. The odd lane requires $+1$. This excludes every finite common return.

Finally, for $e\ne f$ with neither ratio equal to two, the integers $ie+jf$, $0\le i,j\le2$, are all distinct. A coincidence would give $e/f\in\{1/2,1,2\}$. The product $P_{e,a}P_{f,b}$ is therefore signed with nine occupied sites. The factors are distinct and irreducible, so every common multiple has degree at least the degree of that product.

At the original prime width $n=\lceil\log_2 p\rceil$ the same two-readout conclusions hold for reductions of these golden factors whenever $\max(e,f)\ln(2+\max(e,f))=o(\ln p)$. Indeed the roots of $P_{e,a}$ comprise $e$ of modulus $\varphi^{1/e}$ and $e$ of the reciprocal modulus. The geometric series at each root bounds the absolute norm of a nonzero value of an $n$-digit signed word by $\varphi^n(1-\varphi^{-1/e})^{-2e}$. This is $p^{\ln\varphi/\ln2+o(1)}<p$, so no extra signed return can occur at any chosen reduction modulo $p$. Native zeroes always reduce. No assumption about either multiplicative order is needed for this transfer.

## A single dilation that recovers every word

For every nontorsion unit $\beta$ in the power-radical class above, the two readouts at $\beta$ and $\beta^2$ jointly determine every binary word at every width. Among integers $k\ge2$, only $k=2$ has this property throughout the class. To see this, it suffices to treat a colliding $\beta$ at scale $e$, so $\beta^e\in\{\pm\varphi^{\pm1}\}$. Its absolute logarithmic Weil height equals $h(\varphi)/e$. If $\beta^k$ also collides, its scale must therefore be $f=e/k$, an integer. Conversely if $k\mid e$, the identity $(\beta^k)^{e/k}=\beta^e$ gives this scale. At $k=2$ two integer scales are doubled neighbors, proving the first claim. For any $k\ge3$ one may take a root of $T^{2k}-T^k-1$. Its readouts at scales $k,1$ admit the nine-term common return above.

Outside the power-radical class, even the fixed Lehmer Salem unit $\tau=1.17628\ldots$ has fewer than $2^n$ pairs of outputs at $\tau,\tau^2$ for every sufficiently large $n$. At a fixed Salem unit $z>1$ the embedding of its integer order as a lattice bounds the number of outputs by $O_z(n^{[\mathbb Q(z):\mathbb Q]}z^n)$: the expanding coordinate is bounded by $O_z(z^n)$, the contracting coordinate is bounded, and the neutral coordinates are $O(n)$. A fixed bounded fundamental domain thickens this box by a bounded amount on each side. The same bound applies at $\tau^2$, so the pair counts are at most $\exp[3n\ln\tau+O(\ln n)]$. Here $3\ln\tau<\ln2$. Reduction modulo a prime can only decrease the number of pairs. [The degree-ten unit and its high-order reductions](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md)
