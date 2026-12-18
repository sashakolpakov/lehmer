# The integer recurrence for the labeled powers of a proper progression

Let $`p`$ be prime, $`x\in\mathbb F_p^\times`$, and let $`A=S_n(x)`$ consist of the distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$. Write $`Y=|A|`$. Take integers $`r,B\ge1`$, $`D\ge2`$, and an additive homomorphism $`\pi:\mathbb Z^r\to\mathbb F_p`$. Assume

~~~math
 A\subseteq\pi([-B,B]^r),\qquad
 \pi\text{ is injective on }[-DB,DB]^r.                                 \tag{1}
~~~

All boxes consist of integer points. Write $`u_j\in[-B,B]^r`$ for the unique label of $`x^j`$, for $`0\le j<n`$. Put

~~~math
       m=r+\left\lfloor\frac{r\ln(3B)}{\ln D}\right\rfloor,\qquad
       w=n-m+1.
~~~

**Theorem.** Suppose $`n>2m^2`$, $`\mathop{\mathrm{ord}}_p(x)\ge n`$, $`Y<2^w`$ and $`D\ge2^m\sqrt n`$. There is a monic irreducible integer polynomial $`P`$ of degree $`d\le m`$, with constant coefficient $`\pm1`$ and nontorsion roots, satisfying $`P(x)=0`$ modulo $`p`$. Its recurrence holds at every shift inside the entire list of labels. It is the unique monic rational recurrence of least degree valid on the list.

For any root $`\alpha`$ of $`P`$ there is a rational linear map $`\Phi:\mathbb Q(\alpha)\to\mathbb Q^r`$ with

~~~math
                    u_j=\Phi(\alpha^j),\qquad 0\le j\lt n.                 \tag{2}
~~~

At every width up to $`w`$ exactly the same binary words agree at $`x`$ and $`\alpha`$. This holds through the full width $`n`$ if $`d\ln n+(n-1)\ln M(P)<\ln p`$.

## From an integer label relation to a recurrence

The label of zero is zero. If a subset sum has label $`u`$, adding an unused power with label $`u_j`$ puts $`u+u_j`$ in the double box. It has the same residue as the label in the original box of the new subset sum. By (1) the labels agree. Induction gives the integer label $`\sum_{j\in I}u_j`$ for every $`I\subseteq[0,n)`$. In each coordinate take all positive entries, then all negative entries, to obtain

~~~math
                    \sum_{j\lt n}|(u_j)_i|\le2B.                           \tag{3}
~~~

For every nonzero $`F(T)=\sum_{j=0}^l f_jT^j`$ with $`F(x)=0`$ and $`\|F\|_\infty\le D`$, (3) shows that $`\sum_j f_j u_{a+j}`$ has coordinates in $`[-2DB,2DB]`$ whenever $`0\le a<n-l`$. Its reduction is zero. A vector in this box is a difference of vectors in $`[-DB,DB]^r`$, so (1) forces the vector to vanish. Thus one small modular polynomial gives an exact integer label relation at **every** allowed shift.

Apply the pigeonhole principle to sums of $`u_0,\ldots,u_m`$ with coefficients in $`[0,D]`$. In each coordinate the range has length at most $`2DB`$ by (3). There are at most $`(2DB+1)^r\le(3DB)^r`$ outputs. The definition of $`m`$ gives $`D^{m+1-r}>(3B)^r`$, so two different inputs agree. Their coefficient difference gives a nonzero polynomial vanishing at $`x`$. Remove any initial power of $`T`$, using $`x\ne0`$, and call the result $`Q`$. It has nonzero constant and leading coefficients, degree $`l\le m`$, and $`\|Q\|_\infty\le D`$. The preceding paragraph gives its recurrence throughout the word. In particular $`l\ge1`$, since the label of one is nonzero.

Extend the first $`l`$ vectors to an infinite rational vector sequence by this recurrence. The given vectors up to $`n-1`$ belong to it. Polynomials in the forward shift annihilating the extended sequence form a nonzero ideal of $`\mathbb Q[T]`$. Let $`P_0`$ be its primitive integer generator with positive leading coefficient. Then $`P_0\mid Q`$, so $`\deg P_0\le m`$ and $`P_0(0)\ne0`$. The shift-zero relation gives $`P_0(x)=0`$ after reduction. More generally, a polynomial of degree at most $`m`$ giving a recurrence on the finite word annihilates the extension. Its first $`l`$ shifted evaluations vanish, and evaluations at later shifts satisfy the recurrence of $`Q`$. The inequality $`n\ge2m`$ supplies these first $`l`$ evaluations. This proves uniqueness of the least-degree recurrence on the finite word.

Take any signed polynomial $`F`$ of degree below $`w`$ with $`F(x)=0`$. Its first $`m`$ shifted label relations vanish by (1) and (3), since their largest site is at most $`(w-1)+(m-1)=n-1`$. Thus $`P_0\mid F`$. There exists such a nonzero $`F`$ since $`2^w>Y\ge|S_w(x)|`$. Trim its initial monomial and change its sign to obtain a monic polynomial with constant term $`\pm1`$. It is still divisible by $`P_0`$. By Gauss's lemma $`P_0`$ is monic with constant term $`\pm1`$.

Choose a monic irreducible factor $`P`$ of $`P_0`$ with $`P(x)=0`$. By multiplicativity of Mahler measure, Jensen's inequality and Parseval, $`M(P)\le M(F)\le\|F\|_2\le\sqrt n`$. Expanding the product over the roots gives $`\|P\|_\infty\le2^m M(P)\le D`$. Hence $`P`$ also gives a recurrence on the finite word and therefore annihilates the extension. Minimality gives $`P_0\mid P`$, so $`P_0=P`$ is irreducible. If $`P=\Phi_j`$ were cyclotomic, then $`\phi(j)=d`$ and $`x^j=1`$. But $`j\le2\phi(j)^2\le2m^2<n`$. The elementary totient bound follows by taking the product of $`\phi(q^a)^2/q^a`$ over the prime powers exactly dividing $`j`$. Each factor is at least one except at $`q^a=2`$, where it is one half.

Define $`\Phi`$ by its values $`u_0,\ldots,u_{d-1}`$ on the power basis. The common recurrence proves (2). We already have $`P\mid F`$ for every signed relation of width at most $`w`$. Conversely $`F(\alpha)=0`$ implies $`F(x)=0`$. This proves the identity of endpoint partitions. At full width a nonzero $`F(\alpha)`$ reducing to zero modulo $`p`$ would have integral norm divisible by $`p`$ with absolute value at most $`n^dM(P)^{n-1}`$. This proves the full-width assertion under the stated strict bound.

## How much of the degree a single label sees

Write $`s=\mathop{\mathrm{rank}}\Phi`$. Then $`1\le s\le\min(r,d)`$. The sequence of $`d-s+1`$ consecutive labels starting at $`j`$ determines $`\alpha^j`$ by a rational linear map. To see this, start with the $`s`$-dimensional row span of $`\Phi`$ in the dual field space. Adjoin its successive images under the dual of multiplication by $`\alpha`$. Whenever this sum stops growing, it is invariant. The operator has irreducible characteristic polynomial $`P`$, so its only nonzero invariant rational subspace is the full space. The row span therefore fills the dual within $`d-s+1`$ readings. Multiplication by $`\alpha`$ gives an invertible rational shift on the space of these stacked readings. In particular $`s=d`$ gives such a shift on the individual labels.

Suppose the endpoint partitions agree through width $`n`$. Put $`L=\prod_\sigma\sum_{j<n}|\sigma\alpha|^j`$, counting each conjugate separately, $`\Gamma=\mathbb Z^r\cap\mathop{\mathrm{im}}\Phi`$, and $`V_\Gamma=|\Gamma\cap[-B,B]^r|`$. For every integer $`h\ge2(d+1)`$ satisfying $`h^dL<p`$,

~~~math
 (d-s)\ln h\le \ln(V_\Gamma/Y)+d\ln(2d)+\ln(d+1)+s\ln3.                \tag{4}
~~~

The native endpoints span affine dimension $`d`$ since they include zero and the first $`d`$ powers. Triangulate their convex hull using all $`Y`$ points as vertices. At least $`Y/(d+1)`$ top-dimensional simplices occur. Positive integer barycentric weights summing to $`h`$ give $`\binom{h-1}{d}\ge(h/(2d))^d`$ distinct sums per simplex, disjoint across their interiors after division by $`h`$. Reduction on the native $`h`$-fold sumset is injective because a difference has absolute norm at most $`h^dL<p`$. On the other hand all resulting residues have labels in $`\Gamma\cap[-hB,hB]^r`$. Split these integer vectors into at most $`(2h+1)^s`$ residue classes modulo $`(2h+1)\Gamma`$. In each class subtract one fixed vector and divide by $`2h+1`$ to inject the class into $`\Gamma\cap[-B,B]^r`$. Comparing counts proves (4). [Native triangulation and norm cutoff](../2026-12-17/how-many-ordinary-sums-a-progression-of-given-volume-can-capture.md#counting-sums-before-reduction-identifies-them)

Independently there are $`s`$ coordinate axes onto which the coordinate projection is injective on $`\mathop{\mathrm{im}}\Phi`$. Thus $`Y\le V_\Gamma\le(2B+1)^s`$. If $`V=(2B+1)^r\le Y^{1+e}`$, taking logarithms gives $`r\le(1+e)s`$.

## The slowly growing ranks at logarithmic width

Apply these results to the finite progression test with $`n=\lceil\log_2p\rceil`$, $`r=O(\ln\ln n)`$, $`g=(\ln Y)/n\to0`$,

~~~math
 D=\lfloor p^{1/(2r)}\rfloor,\qquad V=(2B+1)^r\le Y^{1+e},\qquad
 0\le e\le1.
~~~

Here $`r\ln(3B)\le\ln V+O(r)`$ and $`\ln D=(\ln p)/(2r)+o(1)`$, so $`m\le r+O(rg+r^2/n)`$. In particular $`D\ge2^m\sqrt n`$, $`2m^2<n`$ and $`Y<2^w`$ eventually. [Finite chart conditions](../2026-12-17/ordinary-endpoints-in-progressions-of-prime-power-volume.md#a-restricted-finite-group-problem-still-sufficient-for-a-gap)

The binary support at $`\alpha`$ through width $`w`$ has at most $`Y`$ points. At every width the native log support per site is $`\gg\min(1,\ln M(P))`$, by the native dissociation lower bound and subadditivity of log support. Since $`w/n\to1`$, the recovered source has $`H=\ln M(P)=O(g)`$. Thus $`d\ln n+(n-1)H<\ln p`$ eventually, giving identical partitions on the **full word**. Applying the all-width fair collision bound at this width gives $`g\ge H(1-Ce^{-c/H})`$ for absolute $`c,C>0`$. In particular $`H\le g(1+O(e^{-c'/g}))`$ for an absolute $`c'>0`$. [Native dissociation lower bound](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md#erasing-positions-from-prescribed-supports) · [Fair collision estimate with retention one](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

Finally $`\ln L\le(n-1)H+d\ln n`$. Take $`h=\lfloor (p/L)^{1/d}/2\rfloor`$ in (4), so $`\ln h\gg n/d`$ eventually. The number of dimensions lost by a single label satisfies

~~~math
  0\le d-s\ll d\left(eg+\frac{d\ln(2d)}{n}\right),\qquad
  s\le\min(r,d),\qquad r\le(1+e)s.                                     \tag{5}
~~~

For example, when $`d e g=o(1)`$, (5) gives $`s=d`$ eventually by integrality. In that regime the rational shift acts on the individual given labels. In general (4) bounds the number of additional consecutive readings needed to recover the same shift.

## The two-stride theta test follows from the progression

Keep the logarithmic-width assumptions and $g\to0$. Let $u=4\lfloor\sqrt n/6\rfloor$, take the two largest distinct primes $h,k\le(n-1)/u$, and put $b=h+k$. Let $L_x$ be the least squared coefficient norm of a nonzero polynomial of degree below $u$ vanishing at both $x^h,x^k$ modulo $p$. At every sufficiently large prime in this regime,

```math
          \left|\frac{\ln L_x}{2b}-g\right|\le g e^{-c/g}
```

for some absolute $c>0$. Thus a multiplier passing the progression test at rank $O(\ln\ln n)$ automatically passes the earlier theta test, with a sufficiently small absolute exponent.

Indeed the recovered polynomial has $d=O(\ln\ln n)$ and $H=O(g)$. Its $`h`$th and $`k`$th power polynomials have full degree. A collapse for one of these prime powers would put a primitive root of unity of that prime order in the field generated by two conjugates, of degree at most $d^2$, whereas $h,k\asymp\sqrt n$. The powered minimal polynomials are distinct by their different absolute heights. Their product $Q$ has $M(Q)=e^{bH}$ and $`\|Q\|_2\le4^d e^{bH}`$. A shortest congruence vector must be a multiple of $Q$. Otherwise its evaluation at one powered root has nonzero norm divisible by $p$, with log absolute value at most $d\ln(\sqrt{uL_x})+(u-1)\max(h,k)H=o(n)$. Hence $H\le\ln L_x/(2b)\le H+d\ln 4/b$. The identical full-width partitions give $H(1-Ce^{-c_1/H})\le g\le H+O(d\ln(2n)/n)$ by the native support bounds. Voutier gives $H\gg1/\ln^3(2d)$, so the errors $d/b$ and $d\ln(2n)/n$ are $o(g e^{-c/g})$ in this rank range. Reducing $c$ absorbs the remaining error. [Support bounds and interpretation as the first positive Fourier index](../2026-12-17/a-same-multiplier-theta-coefficient-from-sparse-binary-sums.md#reading-the-ordinary-rate-at-the-original-square-root-width) · [Earlier pair of tests](../2026-12-17/ordinary-endpoints-in-progressions-of-prime-power-volume.md#a-restricted-finite-group-problem-still-sufficient-for-a-gap)
