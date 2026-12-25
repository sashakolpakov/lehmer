# Comparing shift laws for a unit and its powers

## All powers of bounded log measure

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with $H=\ln M(\alpha)$. Assume that

~~~math
 \ln M(\gamma)>H/2\quad
 \text{for every nontorsion algebraic unit }\gamma
                         \text{ of degree at most }d.                 \tag{1}
~~~

For instance take a minimizer of the log binary count $S$ on the first $n$ powers among nontorsion algebraic units, along any sequence with $H\sim S/n\to0$ and $d\ln n=o(S)$. These are the hypotheses on the [lifts of the minimizing prime inputs](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) on the retained bands under failure of uniform growth. Indeed the log binary count at $\gamma$ would be at most $`nH/2+O(d\ln n)<S`$ if (1) failed. To see this, box all conjugates of the binary sum in real or complex coordinates of radius $`n\max(1,|\sigma\gamma|)^n`$. Boxes of side $1/4$ separate distinct algebraic integers by the norm of their difference. Count a complex pair with two real dimensions.

Write $`b_q=\ln M(\alpha^q)`$ and use the [shift law](shift-invariance-of-the-sets-predicting-a-return.md#one-family-of-shifts-for-every-predicted-set) $`\nu_q`$ from the strictly contracting conjugates of $\alpha^q$. For a finite nonempty $A\subset\mathbb Z$ put

~~~math
        D_q(A)=\sum_{j\ge1}\nu_q(j)
                    \frac{|A\triangle(A+qj)|}{|A|}.
~~~

**Theorem.** For every integer $q\ge1$, with an absolute implied constant,

~~~math
      \boxed{\displaystyle
           D_q(A)\ll \frac{b_q}{1-e^{-2b_q}}\sqrt{D_1(A)}.}           \tag{2}
~~~

This also holds without (1) whenever $\mathbb Q(\alpha^q)=\mathbb Q(\alpha)$. In particular, for [sets predicting a return](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#a-family-of-sets-in-the-original-prime-cycle), $`D_1(A)=o(1)`$ by the [single-power estimate](shift-invariance-of-the-sets-predicting-a-return.md#one-family-of-shifts-for-every-predicted-set). Thus $`D_q(A)=o(1)`$ uniformly for $`b_q\le C`$ with any fixed $C$, even when conjugates coalesce. The range includes every integer $q\le C/H$, since $`b_q\le qH`$. One can even let $C$ grow if $`C\sqrt{D_1(A)}=o(1)`$.

The proof uses a single set of rotations which works on every fiber of the power map. This removes all multiplicities before the analytic estimate.

## Tiling the roots over each conjugate

Write $`\mu_s`$ for the group of complex $s$-th roots of unity and $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. We prove that there is a set $`\Omega\subseteq\mu_q`$ of size $q/e$ such that the map

~~~math
   (x,\omega)\longmapsto x/\omega,\qquad
   x\text{ conjugate to }\alpha,\quad\omega\in\Omega,                \tag{3}
~~~

lists every complex $q$-th root of every conjugate of $\alpha^q$ exactly once. If $e=1$ take all of $`\mu_q`$ without any assumption on height.

Write the minimal polynomial of $\alpha$ as $F(T^a)$ with $a$ maximal. Put $c=\gcd(a,q)$, $y=\alpha^c$, $r=q/c$. Then $F(T^{a/c})$ is irreducible by substitution, $[\mathbb Q(\alpha):\mathbb Q(y)]=c$, and all $c$-th roots of each conjugate of $y$ are conjugates of $\alpha$. Hence $\ln M(y)=H$ by counting embeddings. It suffices to prove (3) for $y,r$, then lift each rotation in $`\mu_r`$ to any one of its $c$-th roots in $`\mu_q`$. The lifted list includes all $c$-th roots of each value on the list for $y$.

Put $K=\mathbb Q(y)$, $E=\mathbb Q(y^r)$, $f=[K:E]=e/c$. For any integer $m$ we have

~~~math
     y^m\zeta\in E\text{ for a root of unity }\zeta\in K
                      \quad\Longrightarrow\quad f\mid m.            \tag{4}
~~~

Indeed $`N_{K/E}y=y^f\xi`$ for a root of unity $\xi\in K$. Bézout gives $\gamma=y^g\xi'\in E$ with $g=\gcd(m,f)$ and $\xi'$ another root of unity in $K$. Its degree is at most $[K:\mathbb Q]/f$ and its log measure is at most $gH/f$ by counting the embeddings of $K$ above those of $\mathbb Q(\gamma)$. If $`g<f`$, this nontorsion unit contradicts (1).

The extension $K/E$ is abelian. Indeed $`K(\mu_r)`$ is the splitting field of $T^r-y^r$ over $E$. Over $`E(\mu_r)`$ its Galois group acts on $y$ by multiplication by a subgroup of $`\mu_r`$, of size $l$ say. Then $[K:\mathbb Q(y^l)]=l$ by the $l$ distinct images and the equation of degree $l$. The minimal polynomial of $y$ would have exponent gcd divisible by $l$, since it is the minimal polynomial of $y^l$ evaluated at $T^l$. The exponent gcd $a/c$ is coprime to $r$, forcing $l=1$. Hence $`K\subseteq E(\mu_r)`$.

For $`\sigma\in G=\mathop{\mathrm{Gal}}(K/E)`$ write $`\xi_\sigma=\sigma y/y`$. These elements generate $`\mu_R\subset K`$ for a divisor $R$ of $r$. We have $y^R\in E$, so $f\mid R$ by (4). Write $`\chi_\sigma`$ for the exponent of the action of $\sigma$ on $`\mu_R`$. Commutativity gives

~~~math
                \tau\xi_\sigma/\xi_\sigma
                               =\xi_\tau^{\chi_\sigma-1}
                   \qquad\text{for every }\tau\in G .
~~~

Thus $`y^{\chi_\sigma-1}/\xi_\sigma\in E`$. By (4) we have $`f\mid\chi_\sigma-1`$, so $G$ acts trivially on $`\mu_R/\mu_{R/f}`$. The identity $`\xi_{\sigma\tau}=\xi_\sigma\sigma(\xi_\tau)`$ now gives a homomorphism

~~~math
        G\longrightarrow\mu_R/\mu_{R/f},\qquad
                          \sigma\longmapsto[\xi_\sigma].
~~~

Its image generates the target by the definition of $R$. Both groups have order $f$, so it is bijective.

For any embedding $\tau:K\to\mathbb C$ the conjugates of $y$ over $\tau(y^r)$ are exactly $`\tau(y)\tau(\xi_\sigma)`$ for $\sigma\in G$. The ratios $`\tau(\xi_\sigma)`$ still represent all cosets of $`\mu_{R/f}`$ in $`\mu_R`$ since $\tau$ preserves both groups. Choose any representatives $U$ for $`\mu_r/\mu_R`$. Dividing this fiber first by $`\mu_{R/f}`$ and then by $U$ gives every member of $`\tau(y)\mu_r`$ exactly once. Thus $`U\mu_{R/f}`$ works simultaneously over every conjugate, has size $r/f=q/e$, and proves (3).

## Comparing two products on the circle

For any nontorsion unit $y$ of log measure $a$, let $`B_y`$ be the product of the Blaschke factors with zeros the strictly contracting conjugates of $y$, normalized by $`B_y(0)=e^{-a}`$. Indeed the product of the absolute values of those zeros is $e^{-a}$ by the unit norm. The Taylor coefficients are real since the zero set is closed under conjugation.

The projection of the constant one onto the span of the contracting power sequences in the coefficient Hilbert space is $`1-e^{-a}B_y`$. To see this, the orthogonal complement consists of Hardy space functions vanishing at those zeros, hence equals $`B_y H^2`$ by division by the finite Blaschke product. Multiplication by $`B_y`$ is an isometry and the projection of one onto that subspace is $`e^{-a} B_y`$. Thus for $y=\alpha^q$ the squared coefficients of $`B_y`$ at positive indices, divided by $1-e^{-2a}$, give exactly $`\nu_q`$.

Use normalized Haar measure on the circle. For $`|u|=1`$ put

~~~math
         L_y(u)=\int |B_y(z)-B_y(uz)|^2\,dz .
~~~

By (3), with $`N=|\Omega|=q/e=b_q/H`$,

~~~math
              B_{\alpha^q}(z^q)=\prod_{\omega\in\Omega}B_\alpha(\omega z).
                                                                       \tag{5}
~~~

Both sides are finite Blaschke products with the same zeros including multiplicity, and both are positive at zero. We claim

~~~math
            L_{\alpha^q}(u^q)\ll N\sqrt{H L_\alpha(u)} .              \tag{6}
~~~

Write $`B_\omega=B_\alpha(\omega z)`$, $`C_\omega=B_\alpha(u\omega z)`$ and $`U_\omega=B_\omega/\!C_\omega`$ on the circle. Put $`f=\sum_{\omega\in\Omega} (B_\omega-C_\omega)`$, analytic with $f(0)=0$. Using $`\|1-B_\alpha\|_2^2=2(1-e^{-H})\le2H`$ and $`\Re B_\omega=1-|1-B_\omega|^2/2`$, Cauchy–Schwarz gives

~~~math
   \|\Re f\|_1+
   \left\|\sum_{\omega\in\Omega}(U_\omega-1)-f\right\|_1
                         \ll N\sqrt{H L_\alpha(u)} .
~~~

In the second term each difference equals $`(B_\omega-C_\omega)(\overline{C_\omega}-1)`$. For a principal argument $v$ of a unit complex number $U$, $`|v-\Im U|\ll|1-U|^2`$. Since $`L_\alpha(u)\le8H`$, the sum of the arguments of the $`U_\omega`$ therefore differs from $\Im f$ in $L^1$ by $`O(N\sqrt{H L_\alpha(u)})`$.

For completeness, put $`m=\|\Re f\|_1`$. We have $`\|1-\exp(\mathrm i\Im f)\|_2^2\ll m`$. Take $g$ analytic in the disk with real part the Poisson extension of $`|\Re f|`$ and $g(0)=m$. Both $\exp(f-g)$ and $\exp(-g)$ have modulus at most one and mean $e^{-m}$ on every concentric circle. Hence each has squared distance at most $2m$ from one there. Passing to their unit phases costs a factor at most four in squared distance, by $`|1-z/|z||\le2|1-z|`$ for $z\ne0$. Take the quotient of the phases and then pass to the boundary using continuity of $f$. This proves the assertion. Now $`|1-e^{\mathrm i v}|^2\ll |v|`$ for real $v$, and $`\prod_\omega U_\omega`$ equals the quotient of the two rotated products in (5). Haar measure is preserved by the power map, proving (6).

Finally the coefficient formula gives

~~~math
            \frac{L_{\alpha^q}(u^q)}{1-e^{-2b_q}}
                    =\sum_{j\ge1}\nu_q(j)|1-u^{qj}|^2 .
~~~

Integrating against the probability density $`|\sum_{i\in A}u^i|^2/|A|`$ gives $`D_q(A)`$ by Parseval. The right side of (6) integrates to at most a constant times $`N\sqrt{H(1-e^{-2H})D_1(A)}\ll b_q\sqrt{D_1(A)}`$ by Cauchy–Schwarz. This proves (2).

The argument uses only a probability measure on the circle at this last step. In particular (2) holds on every finite cyclic group with translations taken modulo its order, by using the normalized squared Fourier coefficients of the indicator as the probability weights. One may also replace the indicator by any nonzero function and use the squared norm of its translation difference divided by its squared norm.

## Convolutions and concentration

For a family with $`D_1(A)=o(1)`$ uniformly, let $\epsilon$ be the supremum of $`D_q(A)`$ over the family and $`b_q\le C`$. Then $\epsilon=o(1)$. Take any mixture of the laws of $\pm qj$ with $j$ drawn from $`\nu_q`$, symmetrized by an independent fair sign. For the sum $X$ of $k$ independent such draws, allowing different mixtures,

~~~math
                        \mathbb E|A\triangle(A+X)|
                                   \le k\epsilon |A| .
~~~

This follows by subadditivity, even without independence or symmetrization. If $k\epsilon=o(1)$, the sum is concentrated on a set of at most $`(1+o(1))|A|`$ shifts. Indeed all but $o(1)$ of its probability has $`|A\cap(A+X)|\ge(1-o(1))|A|`$, and the sum of these intersection sizes over all shifts is $`|A|^2`$. For $A\subset[0,n)$ each such shift is $o(n)$, since by subadditivity a shift of size at least $\delta n$ would move $A$ disjointly in at most $\lceil1/\delta\rceil$ steps.

If one independent summand has the law at $q=1$, the largest atom of the sum is at most $e^{2H}-1$ by the [projection estimate](shift-invariance-of-the-sets-predicting-a-return.md#one-family-of-shifts-for-every-predicted-set). Hence its Shannon entropy is at least $\ln(1/H)-O(1)$. The same lower bound holds after conditioning on any event of probability $1-o(1)$, by the bound on each atom. These conclusions constrain the shifts of predicted sets. They leave open the uniform positive rate on the full interval.
