# The common index of all matched middle changes

One way a large family of binary words can fail to give every change is that every difference lies in a fixed congruence class modulo an ideal. Here we bound **all such congruences together**, including their prime powers. The calculation uses the fact that multiplying a change by the multiplier shifts the powers.

## An integral bound from a single family

Let $P$ be the monic minimal polynomial of an algebraic unit $\alpha$ of degree $d$. Put $\mathcal O=\mathbb Z[\alpha]$ and

~~~math
     H=\ln M(P),\qquad
     B=1+H+\frac{d\ln d-\ln|\mathop{\mathrm{disc}}P|}{2d}.
~~~

The Vandermonde determinant and the row norm bound give $B\ge1$, and integrality gives $B\le1+H+\tfrac12\ln d$. For a nonempty family $`\mathcal F\subseteq\{0,1\}^d`$ put

~~~math
 \begin{aligned}
     D&=d\ln2-\ln|\mathcal F|,\qquad C(v)=\sum_{i=0}^{d-1}v_i\alpha^i,
     \\ \mathfrak a&=(C(v)-C(w):v,w\in\mathcal F)\subseteq\mathcal O .
 \end{aligned}
~~~

**Theorem.** For $d$ sufficiently large and $D/d$ smaller than an absolute positive constant, if $H\le1$ then

~~~math
               \boxed{\displaystyle
           \ln[\mathcal O:\mathfrak a]\ll\sqrt{dBD}.}                 \tag{1}
~~~

More precisely there is one monic polynomial $G$ with $|G(0)|=1$, $\deg G\ll D$ and $\ln M(G)\ll D/d$ such that

~~~math
           [\mathcal O:\mathfrak a]\ \mid
                        \ j\,|\mathop{\mathrm{Res}}(P,G)|,\qquad
                  1\le j\le\exp(O(D)).                              \tag{2}
~~~

In particular for **every** rational prime $l$, the reductions of all the differences and their shifts span a subspace of codimension $O(D)$ in $\mathcal O/l\mathcal O$. At all primes not dividing the index they span the whole space. Only the integral ideal, with arbitrary integer combinations, is asserted to have small index. A single binary change has stronger coefficient restrictions.

## One polynomial for the congruences

If $D=0$ then $1\in\mathfrak a$ and we can take $G=1$. Otherwise the hypothesis ensures $|\mathcal F|>1$, so $\mathfrak a$ is nonzero by the power basis. It has finite index since multiplication by any nonzero element of $\mathcal O$ has nonzero integer determinant.

Let $I$ be the inverse image of $\mathfrak a$ in $\mathbb Z[X]$ under evaluation at $\alpha$. We have $XA\in I\Rightarrow A\in I$ since $\alpha$ is a unit. Write $V_w=\mathbb Z[X]_{\lt w}$. At width $w$ minimize

~~~math
            (w-\mathop{\mathrm{rank}}M)\ln\sqrt2+\ln\det M
                   \quad\text{over lattices }M\subseteq I\cap V_w,
~~~

using Euclidean covolume in the span and choosing a greatest-rank minimizer. For all $w\le d$ the minimum is at most $48D$. Indeed a fair full word has one atom of probability at least $e^{-D}$ modulo $\mathfrak a$ since all of $\mathcal F$ agrees. Dropping the last bits can only increase the largest atom. Use the [binary atom comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) in the additive quotient group.

Use the [two-padding lemma (4)](how-much-one-more-reading-can-reveal-at-every-prime.md#selecting-the-span) with threshold $\ln\sqrt2$ and initial width $\lfloor d/2\rfloor$. For some $w$ between $\lfloor d/2\rfloor$ and $d$, the chosen lattice is

~~~math
              M= I\cap G V_h,\qquad
              h=\mathop{\mathrm{rank}}M,\qquad r=\deg G=w-h
~~~

for a primitive integer polynomial $G$ with nonzero constant term. The zero lattice is excluded by the cost bound and small $D/d$. In particular $r\ll D$ and $h\ge d/3$ after decreasing the absolute threshold.

Let $T_Q(n)$ be the covolume of the first $n$ coefficient shifts of $Q$, with $T_Q(0)=1$. For $j_0=[GV_h:M]$ we have

~~~math
                  \ln j_0+\ln T_G(h)=\ln\det M\le48D .              \tag{3}
~~~

Successive orthogonal lengths of the shifts are at least $M(G)$ by Jensen and Parseval, since each residual is $G$ times a monic polynomial. This yields $\ln M(G)\ll D/d$. Both end coefficients thus have absolute value one, and we take the positive leading sign.

The image of $G V_d$ is $G(\alpha)\mathcal O$. Since $d\le3h$, this image can be covered additively by the images of $G V_h$, $X^hG V_h$ and $X^{2h}G V_h$ together. Modulo $\mathfrak a$, each subgroup has order dividing $j_0$, since $M$ and its shifts evaluate into $\mathfrak a$. The order of their sum therefore divides $j_0^3$. Also $r<d$ ensures $G(\alpha)\ne0$. The index of $G(\alpha)\mathcal O$ in $\mathcal O$ is the absolute resultant. Taking $j=j_0^3$ proves (2) by passing through $\mathfrak a+G(\alpha)\mathcal O$. This index argument does not require $G$ itself to belong to $I$.

Modulo $l$, the quotient by $G(\alpha)$ has dimension $\deg\gcd(\overline P,\overline G)\le r$ even at repeated factors. The additional quotient size from the three subgroups is at most $j$. More explicitly the image of $G(\alpha)\mathcal O$ in $\mathcal O/(\mathfrak a+l\mathcal O)$ has at most $j$ elements and the quotient by that image has at most $l^r$ elements. This proves the codimension claim.

## Bounding the resultant by taking a power

For every integer $m\ge1$ the Sylvester determinant and the volume bound for the two blocks of rows give

~~~math
     m\ln|\mathop{\mathrm{Res}}(P,G)|
                    \le \ln T_P(mr)+\ln T_{G^m}(d).                  \tag{4}
~~~

From (3), splitting $d$ shifts into at most three blocks of length at most $h$ gives $\ln T_G(d)\le3\ln T_G(h)\ll D$. Here the consecutive volumes increase since $G$ is monic integral. Apply the [finite Toeplitz inequality for powers (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) to obtain

~~~math
                  \ln T_{G^m}(d)
                      \le m^2(\ln T_G(d)+r/2)\ll m^2 D.
~~~

For the other term we have for every $n\ge0$

~~~math
                 \ln T_P(n)\le
               dB+\tfrac d2\ln(1+n/d)+nH.                            \tag{5}
~~~

Indeed take the matrix of the $d$ root evaluations on $1,X,\ldots,X^{d+n-1}$. Its first $d$ columns give a Vandermonde matrix of absolute determinant $`|\mathop{\mathrm{disc}}P|^{1/2}`$. Multiplying on the left by the inverse of that square block gives the matrix of remainders in the power basis, of the form $[I_d\ A]$. Its integer kernel has basis the columns of the vertical stack of $-A$ and $I_n$. These generate exactly the integer multiples of $P$ at this width by monic division. Their squared volume is $\det(I_n+A^{\mathsf T}A)=\det(I_d+AA^{\mathsf T})$. Thus $T_P(n)$ is the row volume of the evaluation matrix divided by the absolute Vandermonde determinant. Each row at root $z$ has norm at most $\sqrt{d+n}\max(1,|z|)^{d+n-1}$. Multiplication proves (5).

Use $\ln(1+mr/d)\le mr/d$ and $H\le1$ in (4) to get

~~~math
              \ln|\mathop{\mathrm{Res}}(P,G)|
                        \ll dB/m+D+mD .
~~~

Taking $m=\lceil\sqrt{dB/D}\rceil$ proves (1) using (2). A direct use of the two blocks at $m=1$ would leave a term of size $dB$ even for a very small deficit.

## Changes from two starting words

Use the [three intervals](matching-one-prescribed-change-across-two-empty-intervals.md#the-finite-test) with $k=d$, gaps $g=d$ and outside lengths $N$. Work first at the unit. Give each side an independent fair binary starting word with reading $A$ or $B_0$. A starting reading has label the floor of the binary logarithm of its representation count on that side. Let $\mathfrak b$ be the ideal in $\mathcal O$ generated by all signed middle readings that can be added to **both** starting readings with both labels preserved.

For a uniform independent middle word $V$, observe the two totals $A+C(V),B_0+C(V)$ and the two original labels. Let $\mathcal F$ be all middle words compatible with this observation. Each $C(V)-C(w)$ for $w\in\mathcal F$ is a permitted simultaneous change. Thus $\mathfrak a\subseteq\mathfrak b$ since the differences with this one base word generate the same ideal. With $b=h_N/N$ the ordinary fair binary entropy per site,

~~~math
                 \mathbb E D\le 4db+2\ln(N+1)=:d\eta .               \tag{6}
~~~

Indeed conditional entropy is at most expected log support, and information in the totals is at most $2(h_{N+2d}-h_N)$ by filling the gaps and using conditional independence of the sides. The increments of $h_n$ decrease by data processing, so this is at most $4db$. The labels have at most $(N+1)^2$ possible joint values.

For $0<\tau<1$ and $\eta/\tau$ sufficiently small, with probability at least $1-\tau$ over just the two outside words,

~~~math
 \boxed{\displaystyle
    \ln[\mathcal O:\mathfrak b]\ll d\sqrt{B\eta/\tau},\qquad
    \max_{l\ {\rm prime}}\dim_{\mathbb F_l}
       \left(\mathcal O/(\mathfrak b+l\mathcal O)\right)
                                            \ll d\eta/\tau.}           \tag{7}
~~~

Apply Markov to (6), use the theorem and forget the auxiliary row. The same ideal works at every prime, including primes dividing the discriminant. If one additionally allows arbitrary fixed labels on the two starting words with at most $e^s$ possible joint values, append them to the observation and replace $\eta$ by $\eta+s/d$. For such labels compatibility asks for replacement words with all labels unchanged.

## Returning to the finite experiment

If uniform exponential growth fails, take the units and reducing primes in the [degree transfer](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths), so $H\to0$ and the primes have bit length $d^2$. We can use the original $N=d\lceil\log_2 d\rceil^2$, or increase it to $N=d\lceil\log_2 d\rceil^3$ at the same primes. Indeed for $w=N+2d$ every signed difference supported on a width $w$ that is nonzero at $\alpha$ has absolute norm at most $w^d e^{(w-1)H}<p$ eventually. The comparisons at either outside block therefore agree exactly, including the count labels. Use the signed coefficient vectors from the prime test as polynomials to form the ideal in the stated order.

For both choices $\eta=o(1)$ by the [embedding count](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md), which gives $b\le H+d\ln(1+2N)/N$. Taking $\tau\to0$ slowly, (7) bounds the simultaneous codimension by $o(d)$ and the log index by $o(d\sqrt{\ln d})$. If $B\eta\to0$, the log index is even $o(d)$. This holds for instance for bounded $B$, or when $H\ln d\to0$ using the larger $N$. The latter rate on $H$ is an extra condition.

A nontrivial congruence is still possible. For example the family of all words of weight $\lfloor d/2\rfloor$ has deficit at most $\ln(d+1)$, but all differences are divisible by $\alpha-1$. At a nontorsion unit this last ideal has index $|P(1)|$. The estimate limits the size of a simultaneous obstruction. It does not prove that the ideal is the whole ring, nor that a specified element of the ideal is itself an allowed binary change.
