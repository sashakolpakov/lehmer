# The largest binary atom and the size of the support in any abelian group

Let $z_1,\ldots,z_w$ be any elements of an abelian group, with repetitions allowed. Write $Y=\sum_i B_i z_i$ for independent fair bits and set

~~~math
         A=-\ln\max_y\Pr(Y=y),\qquad S=\ln|\mathop{\mathrm{supp}}Y|,
         \qquad \Lambda=\left\{a\in\mathbb Z^w:\sum_i a_i z_i=0\right\}.
~~~

Write $\det M$ for the covolume of an integer sublattice in its real span, including $\det 0=1$. All constants below are absolute.

**Theorem.** With $\tau=\sqrt2$,

~~~math
     A\le S\le 2\min_{M\subseteq\Lambda}
                 \big((w-\mathop{\mathrm{rank}}M)\ln\tau+\ln\det M\big)
               \le96A .                                                  \tag{1}
~~~

In particular, a single fiber of mass $\delta$ forces at most $\delta^{-96}$ distinct subset sums. This holds for arbitrary torsion in the group. The same comparison holds with any Rényi entropy of $Y$ between the two endpoints. The last inequality in (1) is the part that needs a Gaussian lattice estimate. We use [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19).

For ordinary powers, (1) removes a factor $\ln\ln R$ in the determinant estimate at stride one in [the root of unity twist argument](the-resultant-contribution-of-each-root-of-unity-twist.md). We give the consequences at the end.

## Counting the projected cube

Fix any $M\subseteq\Lambda$ of rank $w-k$, write $M_0$ for its saturation in $\mathbb Z^w$, and put $D=\det M_0$. Project orthogonally onto $`\mathop{\mathrm{span}}(M)^\perp`$ by $\pi$. The lattice $L=\pi\mathbb Z^w$ has rank $k$ and determinant $1/D$, by completing a basis of $M_0$ to an integer basis of $\mathbb Z^w$ and projecting. Two words giving the same projection differ by an element of $M_0$, so at most $[M_0:M]$ values of $Y$ are possible for each projection.

Write $v_i=\pi e_i$ for the projected coordinate vectors and $Z=\sum_i[0,v_i]$ for their zonotope. In orthonormal coordinates the matrix with columns $v_i$ has orthonormal rows, so its maximal minors $b_I$ satisfy $\sum_I b_I^2=1$ by Cauchy–Binet. A nonzero minor has absolute value at least $1/D$, the lattice determinant. Therefore

~~~math
                \mathop{\mathrm{vol}}_k Z=\sum_I |b_I|\le D.
~~~

The volume formula follows by induction. Adding a nonzero segment increases volume by its length times the volume of the orthogonal projection of the previous zonotope perpendicular to the segment, by integration along lines. The new terms of the minor sum satisfy this same rule. Take volume one in dimension zero.

Choose a basis of the real span among the columns, generating a sublattice $L_0$ of $L$. Its half-open fundamental parallelepiped lies in $Z$. Within one coset of $L_0$, translating the parallelepiped by each point of $L\cap Z$ in that coset gives disjoint sets in $2Z$. Multiplying the resulting bound by $[L:L_0]$ yields

~~~math
              |L\cap Z|\le 2^k D\mathop{\mathrm{vol}}_k Z\le2^kD^2 .
~~~

Thus $`|\mathop{\mathrm{supp}}Y|\le 2^kD^2[M_0:M]\le2^k(\det M)^2`$, also valid for $k=0$. This proves the first two inequalities in (1).

## A Gaussian bound relative to the integer lattice

For a lattice $L$ put $`\Theta_L(t)=\sum_{v\in L}\exp(-\|v\|^2/(2t^2))`$. Call a lattice weakly stable if every sublattice has determinant at least one. The cited Gaussian estimate with its parameter $\sqrt{2\pi}t$ gives the following bound with $c=1/(4\pi e)$,

~~~math
            \ln\Theta_L(t)\le -\mathop{\mathrm{rank}}(L)\ln(1-e^{-c/t^2})
                   \quad\text{for weakly stable }L .                    \tag{2}
~~~

Translates have Gaussian sum at most the centered sum, by Poisson summation. Thus for a primitive sublattice $B$ of $L$ and the orthogonal quotient $L/B$,

~~~math
                  \Theta_L(t)\le\Theta_B(t)\Theta_{L/B}(t).             \tag{3}
~~~

Here and below the orthogonal quotient means the projected lattice in the orthogonal complement of the span of $B$.

We need a relative estimate when a lattice contains short spanning vectors. Fix $0<a<1$. Suppose that $L$ has rank $r$, is spanned over the reals by lattice vectors of norm at most one and that $L/a$ is weakly stable. Then

~~~math
       \ln\Theta_L(t)\le r\ln\Theta_{\mathbb Z}(t)
                    +\varepsilon_a(t)\ln(1/\det L),\qquad
                     \varepsilon_a(t)\longrightarrow0
                     \quad(t\downarrow0).                              \tag{4}
~~~

This estimate keeps the exact integer-lattice term, even when $\ln(1/\det L)$ is very small compared with $r$.

For a nonzero lattice let its minimum slope be the least value of $(\det B)^{1/j}$ among sublattices of positive rank $j$. A minimum exists by discreteness in each exterior power. A minimizing sublattice is primitive. Removing it leaves a quotient of minimum slope at least the old minimum, since determinants multiply when one lifts a quotient sublattice and includes the kernel. All successive orthogonal quotients retain a spanning family of vectors of norm at most one.

Start at $L$ and continue until the quotient is zero.

* Whenever the current minimum slope is at least $a$, remove a shortest nonzero vector. It is primitive of length $\ell\in[a,1]$. In the quotient, a rank-$`j`$ sublattice of determinant $b$ lifts to a rank-$`(j+1)`$ sublattice of determinant $\ell b\ge a^{j+1}$. Therefore the next minimum slope is at least $a^2$ if the quotient is nonzero.
* Whenever the minimum slope is less than $a$, remove a minimizing sublattice $B$ of rank $j$ and slope $\lambda$. By the preceding observations $a^2\le\lambda<a$ and $B/\lambda$ is weakly stable.

For each such $B$, (2) gives $\ln\Theta_B(t)\le-j\ln(1-e^{-ca^4/t^2})$. This is at most $o_a(1)\ln(1/\det B)$ since $\ln(1/\det B)\ge j\ln(1/a)$. For each single vector removed,

~~~math
  \ln\Theta_{\mathbb Z}(t/\ell)-\ln\Theta_{\mathbb Z}(t)
       \le\ln(1/\ell)\sup_{0\lt u\le t/a}
                          u\frac{d}{du}\ln\Theta_{\mathbb Z}(u)
       =o_a(1)\ln(1/\ell).
~~~

The supremum tends to zero since the logarithmic derivative is bounded by $2\sum_{j\ge1}(j/u)^2 e^{-j^2/(2u^2)}$. Apply (3) successively. All the logarithms of inverse determinants are nonnegative and add to $\ln(1/\det L)$, giving (4).

For the numerical constants in (1), take $a=1/\sqrt2$ and $t=1/(4\pi\sqrt2)$. Then one may use $\varepsilon_a(t)=1/3$. Indeed $ca^4/t^2=2\pi/e$ and

~~~math
         -\ln(1-e^{-2\pi/e})<\ln(10/9)<\tfrac16\ln 2
                                       =\tfrac13\ln(1/a).
~~~

Here $2\pi/e>2.305>\ln 10$, using $\pi>3.14$, $e<2.72$ and the exponential series through degree eight at $2.305$. Also $t/a=1/(4\pi)<1/12$. For $u\le1/12$ the derivative bound above is at most $2\sum_{j\ge1}e^{-36j^2}<1/3$, since $x^2e^{-x^2/2}\le e^{-x^2/4}$ for $x\ge12$.

## Choosing a sublattice of the kernel

Take $\tau=\sqrt2$. Among the minimizers in (1) take one of largest rank, say $M$ of rank $r=w-k$. A minimum exists by discreteness at each rank. The lattice $M$ is primitive in $\Lambda$. Let $\Gamma$ denote the orthogonal projection of $\Lambda$ off $`\mathop{\mathrm{span}}M`$.

The [variational lattice comparisons](the-resultant-contribution-of-each-root-of-unity-twist.md#extracting-a-polynomial-on-an-interval-of-widths) show that $\Gamma/\tau$ and $`\tau M^*`$ are weakly stable. Indeed every rank-$`j`$ projected sublattice has determinant at least $\tau^j$ by lifting it and comparing the objective with that of $M$. Every rank-$`j`$ orthogonal quotient of $M$ has determinant at most $\tau^j$ by comparison with its kernel, so its dual has determinant at least $\tau^{-j}$. These duals account for all primitive sublattices of the dual $`M^*`$.

For $s>0$ let $g_s$ be the probability on $\mathbb Z$ proportional to $e^{-j^2/(2s^2)}$. Its characteristic function on the circle in turns satisfies

~~~math
              0\lt e^{-2\pi^2s^2\|t\|_{\mathbb R/\mathbb Z}^2}
                            \le\widehat g_s(t)\le1 .
~~~

This follows from Poisson summation by pairing opposite terms at the representative of $t$ nearest zero. For $b=\lceil2s^2\rceil$,

~~~math
     \cos^{2b}(\pi t)\le e^{-b\pi^2\|t\|_{\mathbb R/\mathbb Z}^2}
                     \le\widehat g_s(t).                                \tag{5}
~~~

The first bound follows by integrating the logarithmic derivative on the half interval.

For the projection take $s=2\sqrt2$ and use

~~~math
     \Theta_\Gamma(s)\le
          \left(\frac{\sqrt{2\pi}s/\tau}{1-e^{-4\pi/e}}\right)^k.       \tag{6}
~~~

Indeed successively remove minimum-slope sublattices as in (4). Each block has slope $\lambda\ge\tau$, and after scaling by $1/\lambda$ is unimodular and weakly stable. Its dual is also weakly stable by the orthogonal quotient formula for determinants. On this normalized block of rank $j$, increase the Gaussian width from $s/\lambda$ to $s/\tau=2$. Poisson summation gives a factor $(\sqrt{2\pi}s/\tau)^j$ at this width and a dual Gaussian sum at width $1/(4\pi)$, bounded by $(1-e^{-4\pi/e})^{-j}$ by (2). Apply (3) and use $`\mathop{\mathrm{rank}}\Gamma\le k`$.

With this $s$, (5) and Fourier inversion give

~~~math
                       g_s^{\otimes w}(\Lambda)\ge e^{-2bA}.             \tag{7}
~~~

Indeed integrate the products of the characteristic functions over the character group of $\mathbb Z^w/\Lambda$ with normalized Haar measure. The product of the cosine powers in (5) integrates to the probability of a return for the sum of $b$ independent differences of binary words. Taking all $2b$ words in a single largest fiber suffices. Here $b=16$ and this argument uses no division by two in the group.

The lattice $`M^*`$ is spanned over the reals by the projections of the coordinate vectors onto $`\mathop{\mathrm{span}}M`$. Indeed these projections have integral pairings with $M$ and span that space. They all have norm at most one. Thus (4) applies with $a=1/\tau$, whether or not $M$ is saturated in the full integer lattice. Put $t=1/(2\pi s)=1/(4\pi\sqrt2)$ so the error coefficient in (4) is at most $1/3$. Poisson summation on $M$ and $\mathbb Z$ gives

~~~math
 \begin{aligned}
 g_s^{\otimes w}(M)
    &=\frac{(\sqrt{2\pi}s)^{-k}}{\det M}
                  \frac{\Theta_{M^*}(t)}{\Theta_{\mathbb Z}(t)^w}
    \\ &\le(\sqrt{2\pi}s)^{-k}(\det M)^{-2/3}.
 \end{aligned}
~~~

Finally combine (3), (6) and (7) to obtain

~~~math
        32 A\ge k\ln\big(\tau(1-e^{-4\pi/e})\big)+\tfrac23\ln\det M
             \ge\tfrac23\big(k\ln\tau+\ln\det M\big).
~~~

The last step uses $-\ln(1-e^{-4\pi/e})<\tfrac13\ln\tau$ by the numerical bound after (4). This proves (1).

## Consequences for ordinary powers

For a nontorsion algebraic unit $\alpha$ of degree $d$ let $A_N(\alpha)$ denote the negative log largest atom at the first $N$ powers. Write $R=N/d$. With absolute constants, for all sufficiently large $R$,

~~~math
                       A_N(\alpha)\gg d R^{1/5}(\ln R)^{3/5}.           \tag{8}
~~~

To see the change in the [twist argument](the-resultant-contribution-of-each-root-of-unity-twist.md#selecting-the-width-and-applying-the-index-inequality), use the same $\tau$ from (1) at all widths $W\le w\le2W\le N$. Then $k_w+\ln\det M_w\ll A_N(\alpha)$ by (1), since deleting independent sites can only increase the largest atom. At $A_N(\alpha)=o(W)$ the [consecutive shift argument (3)](the-resultant-contribution-of-each-root-of-unity-twist.md#extracting-a-polynomial-on-an-interval-of-widths) gives a primitive $G_1$ divisible by the minimal polynomial and satisfying

~~~math
              \deg G_1+\ln T_{G_1}(W)\ll A_N(\alpha).
~~~

Here $T_G(W)$ is the covolume of the first $W$ shifts of $G$. In the linked proof replace $D_R$ by one throughout. Explicitly, take

~~~math
     Q=\tfrac1{64}R^{2/5}(\ln R)^{1/5},\quad L=\ln Q,\quad
     Y=\sqrt{QL},\quad W=\lceil dQY/L\rceil .
~~~

As before $8QW/(dR)\to 8\cdot64^{-5/2}\sqrt{5/2}<1/2$ and $Q^2=o(R)$, so the stride widths still fit. Assuming $E=A_N(\alpha)=o(dY)$ gives $E=o(W)$. The amplified test at the selected strides is unchanged. With $Q/(2L)\le u\le5Q$ the sum of the twist counts, take $m=\lceil\sqrt u\rceil$. Then $m\ll u/L$, $E/(dL)=o(m)$ and $mE+uE/L=o(W)$. Thus the same factors survive the gcd removal, and the resultant comparison becomes $mduL\ll(m^2+u)E$. This yields $E\gg dmL\gg dY$, a contradiction. The composition reduction is unchanged, proving (8).

If $A_n(\alpha)\le ns$ for small $s>0$, set

~~~math
                       Z_0(s)=s^{-5/4}(\ln(1/s))^{3/4}.
~~~

Then $d\ll n/Z_0(s)$ by independence on the first $d$ sites followed by inversion of (8). Indeed $n/d\ge (\ln2)/s$, giving $\ln(n/d)\gg\ln(1/s)$. As in [the curvature bound (15)](the-resultant-contribution-of-each-root-of-unity-twist.md#curvature-and-a-comparison-at-each-prime), at $j=\lfloor c_0 d Z_0(s)\rfloor$ for sufficiently small fixed $c_0>0$ one gets $A_j(\alpha)-2js\gg dsZ_0(s)$. Consequently $C_n\gg d b_n Z_0(b_n)$ in that first-bit experiment.

For a prime $p$, $n=\lceil\log_2p\rceil$, and $x$ of order at least $n$, let $A_n(x)$ be the same quantity computed in $\mathbb F_p$. The [common lift theorem (1)–(2)](a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md) now holds under the conditions

~~~math
             A_n(x),A_n(x^q)\le ns,\qquad q s^2\le c_3,                \tag{9}
~~~

for any integer $q\ge1$, with degree bound $d(\gamma)\ll n/Z_0(s)$ for $\gamma=\alpha,\alpha^q$. Here $c_3>0$ and the upper cutoff for $s$ are absolute, and $p$ is sufficiently large.

Indeed (1) at $k=\lfloor n/3\rfloor\le w\le2k$ gives $k_w+\ln\det M_w\ll ns$ at each modular reading. The same saturation and shift argument gives $G_x,G_{x^q}$ of degree $O(ns)$ with $\ln T_{G_z}(k)\ll ns$. The bound for the number of words modulo $M_w$ from the projected cube is $\exp(O(ns))$, so a fiber of mass at least $\exp(-O(ns))$ yields a signed difference, a monic unit polynomial after trimming, and the same peak estimate at every root as in the linked proof. For $m=\lceil\sqrt q\rceil$ the width $U=\deg G_x^m+\deg G_{x^q}(X^q)+1$ satisfies $`U/(mk)\ll \sqrt q\,s`$ and $U/(qk)\ll s$. Thus the [two-width estimate (5) and resultant comparison (6)](a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) cost $O(qns)$ in place of $O(qns\ln\ln(1/s))$. In the absence of a marked common factor the lower bound remains $m\ln p$, contradicting (9) for small $c_3$. The exclusion of torsion and the bound on log measure are unchanged. Use (8) for the degree estimate.
