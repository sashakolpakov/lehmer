# The norm of one positive three-term sum at a Salem number

Let $b>1$ be a Salem number of degree $d$. Choose integers $0<u<v$ with $v\ne2u$, and put $N=|N_{\mathbb Q(b)/\mathbb Q}(1+b^u+b^v)|$. Let $\theta=1.324717\ldots$ be the positive root of $X^3-X-1$. For each fixed $\kappa<\ln\theta$ there is a constant $c_\kappa>0$ such that

~~~math
             N\le e^{\kappa d}\quad\Longrightarrow\quad
             v\ln b\ge c_\kappa d .
~~~

In particular a **single** nonarithmetic three-term sum that is an algebraic unit and has span $v\le Cd$ gives $\ln b\ge c_0/C$. The ratio of the two gaps can be arbitrarily large. All positions spaced $s$ apart have distinct binary subset sums when $s>(C/c_0)\ln2$, by comparing the largest power with the sum of its predecessors. On an eligible prime prefix marked by $b$ the signed equalities lift, so the same selection applies to the original positions. The proof gives existence of $c_\kappa$. [Original-prime transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

At the original prime $p$ the norm can be read by computing the resultant with the marked factor modulo $p$. Indeed a prefix of width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ gives $d<a$ and $M(b)\le\sqrt a$ by the coefficient norm of a signed collision. If $v\le Cd$, the positive integer $N$ is at most $3^d b^v\le 3^a a^{Ca/2}<p$ for all sufficiently large $p$ at each fixed $C$. The least nonnegative resultant residue equals $N$. The same argument for an all-positive polynomial of span $v$ uses the number of its terms in place of three, which is at most $v+1$ for the zero-one coefficients below.

## The limiting norm

Write $g=\gcd(u,v)$ and $m(Q)=\ln M(Q)$ for logarithmic Mahler measure. Along **any** sequence with $v\ln b/d\to0$,

~~~math
           \frac{\ln N}{d}-m(1+X^{u/g}+X^{v/g})\longrightarrow0 .
~~~

Here $d\to\infty$ since the positive heights $\mathrm h(b)=\ln b/d$ tend to zero and bounded degree would contradict Northcott's theorem. The two positive real embeddings at $b,b^{-1}$ contribute nonnegative logarithms whose sum is at most $2\ln3+v\ln b=o(d)$. On each of the other $d-2$ embeddings write $y=\sigma(b)^u$ and $z=\sigma(b)^v$. They both lie on the unit circle.

Pass first to a subsequence on which $v/g$ stays bounded. After further extraction the pair $(u/g,v/g)=(i,j)$ is constant. The conjugates of $b^g$ equidistribute on the unit circle by Bilu's theorem, since these nontorsion numbers have height at most $v\ln b/d\to0$. Repetitions of conjugates when read in the field of $b$ have equal multiplicity. Omitting the two real embeddings changes averages of bounded functions by $o(1)$. The limiting distribution of $(y,z)$ is therefore the image of normalized circle measure by $w\mapsto(w^i,w^j)$.

On a subsequence with $v/g\to\infty$, each nonzero character $(r,s)\in\mathbb Z^2$ has $ru+sv\ne0$ eventually by coprimality of the normalized indices. The nontorsion numbers $b^{ru+sv}$ have height at most $(|r|+|s|)v\ln b/d\to0$. Bilu's theorem therefore makes the normalized angular average of that character tend to zero. Angular projection extends to a bounded continuous function on the nonzero complex numbers. The omitted two embeddings have total mass $2/d$, so the character criterion gives normalized Haar measure on the full two-dimensional torus in this case. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

To pass to the singular integrand, on the unit torus one has

~~~math
 |1-y^3|\le2|1+y+y^2|
        =2\big|\,|1+y|^2-1\,\big|\le6|1+y+z|.
~~~

The negative logarithmic tails of $|1-y^3|$ are uniformly integrable along the sequence. Indeed set $w=b^{3u}$, so $\mathrm h(w)\to0$. The full mean of $\ln|1-\sigma(w)|$ is nonnegative by the nonzero integral norm. For each $L>0$ truncate below at $-L$. The mean of the truncated function converges to its circle integral by Bilu: above $\ln2$ its excess is at most $\ln^+|\sigma(w)|$, of mean $\mathrm h(w)\to0$. Hence the limsup of the mean loss under truncation is bounded by this truncated integral. The latter tends to zero by Jensen's formula for $1-X$. Restriction to the compact embeddings preserves this bound on nonnegative losses. The displayed inequality transfers it, with a shift of $\ln6$, to $\ln|1+y+z|$, whose positive part is bounded by $\ln3$. The zero set on either limiting torus has measure zero by the same inequality since $y$ has uniform circle distribution.

It follows that the normalized logarithmic norm converges to $m(1+X^i+X^j)$ on each fixed-slope subsequence and to $m(1+Y+Z)$ when $v/g\to\infty$. In the latter case $m(1+X^{u/g}+X^{v/g})$ has that same limit by the Boyd–Lawton theorem. The alternatives exhaust subsequences and prove the stated asymptotic. Since $v\ne 2u$, each normalized univariate trinomial has a nonreciprocal irreducible factor. Indeed a product of factors reciprocal up to sign is itself reciprocal up to sign. The polynomial is monic with constant term one, so Smyth's theorem gives logarithmic measure at least $\ln\theta$. A sequence contradicting the claimed $c_\kappa$ would now have $v\ln b/d\to0$ and $d^{-1}\ln N\le\kappa<\ln\theta$, an impossibility. [Boyd–Lawton convergence](https://arxiv.org/abs/2203.12259) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## Four positive terms and two blocks of arbitrary length

The same conclusion holds for $B(X)=1+X^i+X^j+X^v$, $0<i<j<v$, when $i+j\ne v$. It also holds for two nonoverlapping full arithmetic blocks with the same stride $u$, namely

~~~math
 B(X)=\sum_{j=0}^{r-1} X^{uj}+X^t\sum_{j=0}^{s-1}X^{uj},
 \qquad t>(r-1)u,\qquad v=t+(s-1)u .
~~~

Here $r,s\ge1$ are unrestricted. Require the support to differ from its reflection about $v/2$; in particular unequal block lengths and a gap $t-(r-1)u$ different from $u$ suffice. In both statements $N=|N(B(b))|$ and the exact asymptotic is $d^{-1}\ln N-m(B)\to0$ as $v\ln b/d\to0$. Nonreciprocity again gives $m(B)\ge\ln\theta$, hence the same positive-fraction implication with a uniform constant for these shapes.

For the four-term calculation one can compare directly with a moving circle distribution. For any fixed number of positive integer exponents $e_k\le 2v$, the average of a fixed continuous function of the compact conjugate coordinates $\sigma(b)^{e_k}$ differs by $o(1)$ from its circle mean at $w^{e_k}$. For each fixed character, the scalar frequency $\sum_k n_k e_k$ is either zero, giving the same constant in both means, or gives a nontorsion power of height tending to zero, to which Bilu applies. Approximation by trigonometric polynomials proves the comparison. This permits the dimension and the integer relations of the power coordinates to change along the sequence.

For three unit phases $y,z,w$ with any fixed choice of their signs absorbed in their values, put $G=1+y+z+w$. The identity

~~~math
              (1+y)(1+z)(1+w)=G+yzw\,\overline G
~~~

gives $|(1+y)(1+z)(1+w)|\le2|G|$. Each binomial on the left has uniformly integrable negative logarithm on the compact conjugates by the preceding norm argument for $1\pm b^e$. On the comparison circle its absolute value has the same law for every nonzero exponent $e$. The negative tail of $\ln|G|$ is therefore uniformly integrable on both sides. For instance, if three nonnegative variables have a sum exceeding $L$, subtracting $L$ and taking the positive part is bounded by the sum of their positive excesses above $L/3$. Applying the continuous-function comparison with a lower truncation now proves the four-term assertion, since the two real conjugates of the positive sum have negligible normalized logarithms.

For the blocks, multiply $B$ by $1-X^u$ to get $G=1-X^{ru}+X^t-X^{t+su}$. Under the nonreciprocity hypothesis its four exponents are distinct: $t=ru$ would give one full progression. At least one block has length two or greater, so $u\le v$ and the exponents of $G$ are at most $2v$. The four-term identity applies on the compact embeddings with the indicated signs. The positive part of $\ln|G|$ at the real pair contributes at most $2\ln4+(v+u)\ln b$. For the negative part there, $B(b),B(b^{-1})\ge1$, so the losses are bounded by those of $\ln|1-b^{\pm u}|$. Their normalized sum tends to zero by the binomial uniform integrability already proved and the real pair's mass $2/d$. Thus $d^{-1}\ln|N(G(b))|-m(G)\to0$. Subtract the binomial norm, whose normalized logarithm tends to $m(1-X^u)=0$ by the same truncation argument. This proves the claim even when the number of positive terms grows.

## A unit triple of unbounded gap ratio and span equal to the degree

For $m$ a positive multiple of 120, let

~~~math
 A=X^2-X-1,\qquad E=1+X+X^m,\qquad
 F=X^{m-1}A+(X^2+X-1)=XE-X^m E(1/X).
~~~

Then $P=F/(X-1)$ is the degree-$`m`$ minimal polynomial of a Salem number $b$, and $E(b)$ has absolute norm one. The two gap lengths in the three-term sum are $1$ and $m-1$.

To see the signature, put $`A^*(X)=X^2A(1/X)`$. The polynomial $`X^{m-1}A-tA^*`$ has exactly one exterior root for $0<t<1$ by Rouché on the unit circle and the two roots of $A$. Consequently $F$ has at most one exterior root at $t=1$. Its zero at one is simple because $F'(1)=5-m<0$. Its value at the positive root of $A$ is positive, so the exterior root $b$ lies strictly between one and that root. Antireciprocity gives exactly one interior root, $b^{-1}$. The monic irreducible factor containing $b$ must also contain $b^{-1}$ since it has constant coefficient of modulus one. Every remaining irreducible factor is cyclotomic by Kronecker's theorem.

At a root of unity $\zeta$ of $F$, put $\eta=\zeta^{m-1}$. Its six signed terms lie in two three-term blocks with unsigned values $`\eta\{1,\zeta,\zeta^2\}`$ and $`\{1,\zeta,\zeta^2\}`$. Partition the six labeled terms into minimal vanishing subsums. If one uses at least two from the same block, Mann's theorem implies that $\zeta$ or $\zeta^2$ has order dividing $2\cdot3\cdot5=30$. Otherwise the partition consists of cross-block pairs. Each pair gives $\eta=\pm\zeta^e$ for some offset $-2\le e\le2$. If all offsets were equal, matching the two index sets $`\{0,1,2\}`$ would force offset zero, and the signs at the three matched indices would give inconsistent values of $\eta$. Two distinct offsets therefore give $\zeta^{2(e-e')}=1$. In both cases the order divides 120. As $120$ divides $m$, we now have

~~~math
               F(\zeta)=(\zeta-1)(\zeta^2+3\zeta+1)/\zeta .
~~~

The quadratic has no root on the unit circle, leaving only $\zeta=1$. It follows that $P$ is irreducible with exactly the required Salem signature. [Mann on minimal rational relations among roots of unity](https://doi.org/10.1112/S0025579300005210)

Modulo $E$, the identity $XF\equiv1+X+X^2$ follows by substituting $X^m=-1-X$. Since $E$ is monic with constant term one, this gives $`|\mathop{\mathrm{Res}}(F,E)|=|\mathop{\mathrm{Res}}(E,1+X+X^2)|=3`$. For the last equality $m$ is divisible by three, so at each primitive third root $\omega$ one has $E(\omega)=2+\omega$. The factor $X-1$ of $F$ already contributes $E(1)=3$, hence $`|\mathop{\mathrm{Res}}(P,E)|=1`$.

## A unit with arbitrarily many positive terms

Let $r\ge6$ be even and write $D_k=1+X+\cdots+X^{k-1}$. Take $E=D_r+X^{2r}$ and

~~~math
 F=XE-X^{2r}E(1/X)
   =X^{r+1}(X^r-D_r)+(XD_r-1).
~~~

This has a Salem factor $P$ of degree $d\gg r$ whose root $b$ satisfies $N(E(b))=1$. Thus the long-block criterion is attained with $r+1$ occupied sites and span comparable to the degree.

The end $X^r-D_r$ has a unique exterior root (the multinacci root), and its reciprocal is $1-XD_r$. The same Rouché deformation gives at most one exterior root of $F$. Here $F(2)>0$ and $F(3/2)<0$: multiplying by $X-1$ gives $X^{2r+1}(X-2)+2X^{r+1}-2X+1$ and $(3/2)^r>4$. There is exactly one exterior root $b\in(3/2,2)$ and one interior root $b^{-1}$ by antireciprocity. The irreducible factor of $b$ contains $b^{-1}$ by its unit constant coefficient. Its degree cannot be two since $2<b+b^{-1}<5/2$. The remaining conjugates lie on the circle. At this root $0<2-b<2b^{-r}$ by the displayed polynomial identity. The positive integer $|P(2)|$ is at most $(2-b)3^{d-1}$ by the other conjugate bounds. This gives $d\gg r$, and clearly $d\le2r+1$. [Multinacci exterior-root proof](shortening-odd-prime-power-periods-in-signed-relations.md#an-arbitrary-number-of-terms-with-no-penalty-in-the-fraction)

At a root of $E$ one has $X^{2r}=-D_r$, hence $X^{r-1}F=D_r^2-X^{r-1}=D_{r-1}D_{r+1}$ there. The nontrivial $`(r-1)`$st roots of unity $z$ have $D_r(z)=1$, and raising to $2r$ permutes them because $r$ is even. Their product of $|E(z)|=|1+z^{2r}|$ equals $|D_{r-1}(-1)|=1$. The nontrivial $`(r+1)`$st roots have $D_r(z)=-z^{-1}$ and raising to $2r+1$ permutes them. Their product of $|E(z)|=|z^{2r+1}-1|$ equals $D_{r+1}(1)=r+1$. The resulting absolute resultant $`|\mathop{\mathrm{Res}}(F,E)|=r+1`$ is already accounted for by the factor $X-1$ of $F$ since $E(1)=r+1$. Every other irreducible factor, including $P$, has absolute resultant one with $E$.

For each of these fixed Salem numbers, completely splitting primes of its normal closure are unbounded. At any such prime $p$ the order $r$ of a reduction satisfies $p\le2^d b^r$ by the nonzero norm of $b^r-1$. Since $b<2$, sufficiently large such primes give $r\ge\lceil\log_2p\rceil$. Their prescribed double-logarithmic prefixes eventually contain $F$, and every signed equality lifts by the original-prime bound. Thus the examples occur in eligible prime inputs. The following exact calculation also checks both a nonarithmetic three-term unit and a nonreciprocal four-term unit at the degree-ten root. [Earlier unit triple](how-many-subsum-norms-are-needed-to-add-a-signed-zero-word.md#a-finite-test-using-three-term-sums-at-a-positive-salem-mark)

~~~gp
D=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1; Q=y^5+y^4-5*y^3-5*y^2+4*y+3;
if(!polisirreducible(D)||D!=x^5*subst(Q,y,x+1/x)||polsturm(Q,[-2,2])!=4||polsturm(Q,[2,3])!=1||polresultant(D,1+x+x^9)!=1||polresultant(D,1+x+x^2+x^10)!=1,error("degree-ten norm or signature"));
m=120; A=x^2-x-1; E=1+x+x^m; F=x^(m-1)*A+x^2+x-1; P=simplify(F/(x-1));
if(!polisirreducible(P)||poldegree(P)!=m||polresultant(P,E)!=1||(x*F-(1+x+x^2))%E,error("unit-triple family"));
r=12; W=sum(j=0,r-1,x^j); E=W+x^(2*r); F=x^(r+1)*(x^r-W)+x*W-1;
if(abs(polresultant(F,E))!=r+1||(x^(r-1)*F-(W^2-x^(r-1)))%E,error("long positive sum"));
~~~
