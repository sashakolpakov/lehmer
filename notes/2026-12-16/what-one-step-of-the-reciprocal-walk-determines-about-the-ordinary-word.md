# What one step of the reciprocal walk determines about the ordinary word

Let $p>3$ be prime, $n=\lceil\log_2p\rceil$ and $\operatorname{ord}_p x\ge n$. Let $M_z$ count the binary words of length $n$ with endpoint $z=\sum_{j<n}\epsilon_jx^j$, and let $Y=\#\{z:M_z>0\}$. Write $e_p(v)=\exp(2\pi i v/p)$. At width $m$ put

~~~math
 f_m(h)=\prod_{j<m}\cos^2(\pi h x^j/p),\qquad
 \rho_m=p^{-1}\sum_h f_m(h),\qquad
 \nu_m(y)=\frac{f_m(1/y)}{p\rho_m-1}\quad(y\ne0),\qquad \nu_m(0)=0.
~~~

This is the probability law of one step from zero. All of its nonzero step weights are positive. For the uniform law $U$ on the whole field, define its overlap with one step by $\omega_m=\sum_y\min(U(y),\nu_m(y))$. Write $D(P\Vert Q)=\sum P\ln(P/Q)$ for relative entropy, with zero-mass terms omitted, and let $U^\times$ be the uniform law on the nonzero field elements.

* At the original width, if $\omega_n\ge n^{-A}$ for any fixed $A$, then for every $\epsilon>0$ all but $\exp(O_{A,\epsilon}(n^{1/2+\epsilon}))$ endpoints have the same multiplicity, either one or two. Both $p-Y$ and the distance from $2^n$ to the nearer of $p,2p$ obey the same bound. If $\omega_n\ge\eta>0$, the error improves to $\exp(O_\eta(\sqrt n\log n))$.
* The reverse relative entropy $D(U^\times\Vert\nu_n)$ determines exactly the excess over the least possible multiplicity variance. In particular $D(U^\times\Vert\nu_n)\le\ln3$ implies that every residue occurs and every multiplicity is one or two. The divergence is zero precisely for a Mersenne prime $p=2^n-1$ and $x=\pm2^j$, $1\le j<n$.
* At width $m=n-2$, uniform positive growth $\ln Y\ge cn$ on a family of marks is equivalent to an exponentially small one-step overlap. It is also equivalent to a linear one-step Shannon entropy deficit $D(\nu_m\Vert U)\ge c'n$. At width $n$ the two orientations of relative entropy give an equivalent test in (4). These equivalences hold at every sufficiently large prime. Establishing the positive exponent uniformly over all eligible marks remains open.

## A reverse entropy measured in integer multiplicities

Put $N=2^n$, $r=N-p$, and $K=\sum_z(M_z-1)(M_z-2)/2$. The summands are nonnegative integers. Every missing endpoint contributes one, and every multiplicity at least three contributes a positive integer. Then

~~~math
  \exp D(U^\times\Vert\nu_n)
      =\frac p{p-1}\sum_z(M_z-N/p)^2
      =\frac{r(p-r)+2pK}{p-1}.                                      \tag{1}
~~~

Indeed the product of $1+e_p(hx^j)$ over $h\ne0$ is one, by evaluating the $p$th cyclotomic polynomial at $-1$. The geometric mean of $f_n$ on the nonzero frequencies is therefore $4^{-n}$. Orthogonality gives $\rho_n=N^{-2}\sum_z M_z^2$. Substitution gives the first equality, and expanding $K$ gives the second. Because $1\le r\le p-1$, the first term on the right is at least one. Every positive $K$ takes the exponential above three. In particular (1) bounds the number of missing endpoints from a scalar observable at the original prime. It also gives $\min(r,p-r)\le2\sum_z(M_z-N/p)^2$.

If the divergence vanishes, necessarily $K=0$ and $r\in\{1,p-1\}$. Parity rules out $r=p-1$, hence $p=2^n-1$, and $n$ is an odd prime. The equality of all nonzero step weights implies $\prod_{j<n}|1+e_p(x^j)|=1$, by their geometric mean. Let $G=\mathbb F_p^\times/\{\pm1\}$ and $m_A$ be the multiplicity function there of the $n$ sites. Since $|1+z|=|1-z^2|/|1-z|$, Franz's independence lemma at prime conductor gives $m_A([2]^{-1}u)=m_A(u)$ for every $u\in G$. Its hypotheses hold since the difference of the two multiplicity functions has total sum zero. [Prime-conductor independence in this normalization](../../research/lehmer-mahler-measure/one-singular-value-identifies-a-high-order-binary-affine-walk.md)

All sites lie in $H=\langle[x]\rangle$, so doubling invariance forces $[2]\in H$. Write $R=|H|$. In cyclic exponent order the multiplicities on $H$ are a constant plus an initial interval of length $n\bmod R$. A nonempty proper cyclic interval has a unique starting boundary, so its translation stabilizer is trivial. Since $[2]\ne1$, we obtain $R\mid n$. Also $R\ge n/2$ and $n$ is an odd prime, so $R=n$. The order of $[2]$ is $n$ as well, since $2^n=1\pmod p$, $n$ is prime and $[2]\ne1$. Thus $H=\langle[2]\rangle$, giving precisely the listed $x$. Conversely these multipliers run through the same sign classes as $1,2,\ldots,2^{n-1}$ and their products telescope in modulus at every nonzero character. This gives $\nu_n=U^\times$. [Coset telescoping](exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#exact-convolution-over-cosets)

## Positive overlap forces nearly constant word multiplicities

All moments in this section average over a uniform $h\in\mathbb F_p$. Put $u=1-n^{-1/2}$. For $|z|=1$ the inequality $u|1+z|^2\le|1+uz|^2$ follows by subtraction. Expanding the regularized logarithm gives

~~~math
 \log f_n(h)\le -n\ln(4u)+L(h),\qquad
 L(h)=2\sum_{k\ge1}(-1)^{k-1}\frac{u^k}{k}
                      \Re\sum_{j<n}e_p(kh x^j).
~~~

For $p\nmid k$ the inner sum has two-norm $\sqrt n$, since the $n$ powers are distinct. For each fixed positive integer $s$ its $2s$-norm is $O_s(\sqrt n)$ by the all-prime moment bound for the original powers. The terms with $p\mid k$ contribute at most $(2n/p)\log(1/(1-u^p))=o(1)$ pointwise. By the triangle inequality, $\|L\|_{2s}\ll_s\sqrt n\log n$. [All-prime moments at the original width](weighted-fourier-moments-of-rational-images-of-a-power-interval.md)

If $\omega_n\ge\eta$, remove an exceptional set of at most $p\eta/2$ frequencies where $L$ exceeds $C_s\eta^{-1/(2s)}\sqrt n\log n$. At least $\eta/2$ of the overlap remains outside their reciprocals, counting only nonzero frequencies. Since $-n\ln u=O(\sqrt n)$, the remaining weight gives

~~~math
 \sum_z(M_z-N/p)^2=4^n(\rho_n-1/p)
       \le (2/\eta)\exp(C_s\eta^{-1/(2s)}\sqrt n\log n).               \tag{2}
~~~

Take $s=1$ for a fixed overlap. For $\eta=n^{-A}$ and any fixed $\epsilon>0$, choose $s>A/\epsilon$. The offset of $N$ from the nearer multiple of $p$ is controlled by (1). Any multiplicity differing from the nearest integer to $N/p$ costs at least $1/4$ in the left side of (2). This proves the nearly constant multiplicity claims. The same estimates hold if one is given $D(\nu_n\Vert U)\le A\log n$ instead, after increasing $A$ by a fixed amount. Indeed the affinity $J=\sum\sqrt{U\nu_n}$ satisfies $J\ge e^{-D(\nu_n\Vert U)/2}$ by Jensen, and $J^2\le2\omega_n$ by Cauchy–Schwarz on the pointwise minimum and maximum.

## Two sites suffice to remove the dyadic exception

Take $m=n-2$ and let $b$ be the largest number of these $m$ positions with all their binary sums distinct. At every sufficiently large prime,

~~~math
 \frac1{2Y}\le\omega_m\le6e^{-b/4096},\qquad
 \frac b{4096}-\ln12\le D(\nu_m\Vert U)\le\ln(2Y),\qquad
 Y\le4\sum_{j\le b}\binom mj.                                         \tag{3}
~~~

For the first lower bound, the width $m$ support has size $Y_m\le 2^m\le p/2$, and $Y_m\le Y$. Hence $\rho_m\ge1/Y_m$ and $\nu_m(y)/U(y)\le 1/(\rho_m-1/p)\le2Y$. This also gives the entropy upper bound. For the other inequality write $A(h)=\Re\sum_{j<m}e_p(hx^j)$. The elementary bound $\ln(1+t)\le t-t^2/4$ for $-1<t\le1$ gives

~~~math
        \log f_m(h)\le-m(\ln2+1/8)+A(h)-A(2h)/8 .
~~~

At most $e^{-b/4096}+e^{-b/64}$ of the uniform frequencies satisfy $A(h)>m/32$ or $A(2h)<-m/4$. Use the exponential moment estimate on translates of a dissociated set, valid with either sign of its real argument, and the invertible dilation by two. At every other frequency $f_m(h)\le2^{-m}e^{-m/16}$. Since $p\rho_m-1\ge1$ and $p2^{-m}\le4$, the contribution there to the overlap is at most $4e^{-m/16}$. Together these give (3), using $b\le m$. The entropy lower bound follows from $e^{-D(\nu_m\Vert U)}\le2\omega_m$. The binary Sauer bound controls $Y_m$ by the displayed sum, and the two remaining bits enlarge the support by a factor of at most four. Thus $\ln Y\gg n$ forces $b\gg n$. Either a linear entropy deficit or exponentially small overlap forces $\ln Y\gg n$ by the opposite side of (3). [Dissociated cosine estimate and binary Sauer bound](../2026-12-13/two-multipliers-with-matching-short-fourier-spectra-and-different-global-growth.md#fixing-the-threshold-and-reducing-to-one-character-sum)

## Both entropy orientations on the full word

Uniform positive growth on any family of eligible marks is also equivalent to the existence of $c>0$ such that every sufficiently large mark in the family satisfies at least one of

~~~math
         D(U^\times\Vert\nu_n)\le\tfrac{15}{16}\ln p,\qquad
         D(\nu_n\Vert U)\ge cn.                                          \tag{4}
~~~

The first alternative gives $p-Y\le K\le p^{15/16}/2$ by (1). For the second, either $Y>p/2$ or $D(\nu_n\Vert U)\le\ln(2Y)$ by the same maximum-density bound used for (3).

Conversely suppose $\ln Y\gg n$. The full-width rank $b_n$ is then $\gg n$ by the binary Sauer bound. Unless the first alternative holds, the variance sum $V=4^n(\rho_n-1/p)$ exceeds $(1-1/p)p^{15/16}$. Apply the two-harmonic estimate at $m=n$. Outside a set of uniform mass at most $2e^{-b_n/4096}$ the reciprocal step assigns total mass at most $2^n e^{-n/16}/V$. Since $p>2^{n-1}$, this is $O(\exp(-(1-\ln2)n/16))$. Thus $\omega_n\le e^{-c'n}$ for some $c'>0$, which gives the forward entropy bound in (4).
