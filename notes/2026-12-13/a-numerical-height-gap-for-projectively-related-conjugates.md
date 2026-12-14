# A numerical height gap for projectively related conjugates

Let $h$ be the absolute logarithmic Weil height, and let $H(u)=[\mathbb Q(u):\mathbb Q]h(u)$. For a nontorsion algebraic unit $u$, this is its logarithmic Mahler measure. Suppose two conjugates of $u$ are related by a rational Möbius map other than $X,-X,1/X,-1/X$. Then $M(u)$ is at least Lehmer's number $\lambda=1.1762808\ldots$ in **every degree**. For $d=\deg u>94$ one has the stronger linear estimate

```math
 H(u)\ge \frac{d}{100}\log(47/16)>0.01077d.
```

A Salem number has only itself and its inverse as real conjugates. A rational Möbius map taking it to a conjugate can only give one of those values, and in degree greater than two this forces the map to be $X$ or $1/X$. Thus the extra symmetry in the theorem places a genuine restriction on the source.

## Interpolating a rational graph at three conjugates

Let $x,y$ be nonzero algebraic integers with $y=R(x)$ for a rational Möbius map $R$. The common field $\mathbb Q(x)=\mathbb Q(y)$ has degree $d$. Write $S=h(x)+h(y)$. If $R$ is not a scalar multiple of $X$ or $1/X$, then for every prime $p>16$ with $d>2p$,

```math
 S\ge\frac{\log(p/16)}{p+3}.                                            \tag{1}
```

For units a rational scalar multiplying $X$ or $1/X$ must be $\pm1$. To prove (1), take the primitive integral graph equation $P(X,Y)=a+bX+cY+eXY$. Its coefficient vector $v$ spans the nullspace of the matrix with rows $(1,x_i,y_i,x_i y_i)$ at any three distinct conjugate pairs. Indeed a second bilinear equation would yield after substitution $Y=R(X)$ a numerator of degree at most two vanishing at all three inputs. It would vanish identically, and the coprime numerator and denominator of $R$ make the two graph equations proportional.

The vector of signed maximal minors is $w=t v$. Its entries are algebraic integers. Primitivity and Bézout give $t$ an algebraic integer, and rank three gives $t\ne0$. At each complex embedding the Euclidean norm of $w$ is at most the product of the three Euclidean row norms by the Gram determinant inequality. Each row norm is at most $2\max(1,|x_i|)\max(1,|y_i|)$. Multiply over the embeddings of a splitting field, use $|N(t)|\ge1$, and take the normalized root. All three pairs have height sum $S$. This gives

```math
 \|v\|_1\le2\|v\|_2\le16e^{3S}.
```

The algebraic integer $P(x^p,y^p)$ lies in $p\mathcal O_{\mathbb Q(x)}$ by the binomial theorem and Fermat's congruence on the coefficients. If nonzero, its absolute norm and the triangle inequality give $`p\le\|v\|_1e^{pS}`$, proving (1). If zero, the numerator of $R(X^p)-R(X)^p$ vanishes at $x$ and has degree at most $2p$. The condition $d>2p$ makes the rational functions identical. Any finite nonzero zero of $R$ would then yield $p$ times as many distinct such zeros on the left as on the right. The same argument applies to poles. Thus $R(X)=cX^{\pm1}$, as claimed.

For conjugate units $S=2H(u)/d$. At $d\ge42$ take $p=19$ in (1). This gives $H(u)\ge(21/22)\log(19/16)>\log(1.1763)$. The inequality can be checked as $(19/16)^{21}>(11763/10000)^{22}$. The published finite-degree minimum covers the remaining degrees. For odd-degree polynomials one can also use Smyth's nonreciprocal bound. Taking $p=47$ proves the linear estimate above. [Mossinghoff, Rhin and Wu, minimal Mahler measures](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

The symmetry occurs in arbitrarily high degrees. Let $\zeta$ be a primitive root of unity of odd prime order $q$. The roots of $X(1-X)=\zeta$ are conjugate algebraic units exchanged by $X\mapsto1-X$. Indeed $1-4\zeta$ has rational norm $(4^q-1)/3\equiv5\bmod8$, hence is not a square in $\mathbb Q(\zeta)$. Each root has degree $2(q-1)$. If they were roots of unity their sum one would force them to be the primitive sixth roots, of product one, contrary to the choice of $\zeta$.

## Four-point determinants without rational coefficients

There is a second estimate for a Möbius map $R$ with arbitrary complex coefficients. Suppose more than $2p$ distinct inputs $x_i$ have nonzero algebraic-integer input and output $y_i=R(x_i)$, where $p>16$ is prime. Unless $R(X)=cX^{\pm1}$,

```math
 \max_i\big(h(x_i)+h(y_i)\big)\ge\frac{\log(p/16)}{4p}.                 \tag{2}
```

Take any four input-output pairs. Their determinant with rows $(1,x_i,y_i,x_i y_i)$ vanishes. The same determinant evaluated at $(x_i^p,y_i^p)$ is divisible by $p$ in the ring of algebraic integers. If nonzero, Hadamard's inequality and the norm give $p\le16\exp(p\sum_{i=1}^4(h(x_i)+h(y_i)))$. If (2) fails, all the powered minors vanish, hence there is a nonzero bilinear equation $G(X,Y)$ through all the powered pairs. Its substitution $G(X^p,R(X)^p)$ has numerator of degree at most $2p$ and vanishes identically. The equation cannot factor into a vertical and a horizontal equation, since both substituted functions are nonconstant. Thus $R(X)^p$ is a rational function of $X^p$. For a primitive $`p`$th root $\xi$, the rational function $R(\xi X)/R(X)$ has $`p`$th power identically one, so it is constant. The unique zero and the unique pole of $R$ must each be fixed by multiplication by $\xi$, leaving only $0$ and $\infty$.

For example any nonmonomial complex Möbius symmetry of the conjugate set in degree $d>86$ forces $H(u)\ge(d/344)\log(43/16)$. This version also applies to a map carrying only a subset of conjugates into another low-height set, provided the number of distinct matched inputs exceeds $2p$. The count concerns matched conjugates or other low-height pairs, and imposes no restriction on the coefficient field.
