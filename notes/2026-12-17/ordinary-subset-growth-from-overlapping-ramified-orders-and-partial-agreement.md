# Ordinary binary sums from cyclotomic readings at overlapping ramified orders

For an integer $`t\ge2`$, choose $`n`$ distinct positions $`0\le j_1,\ldots,j_n<t`$. For every $`a\mid t`$ let $`O_a=\mathbb Z[\zeta_a]`$ and let $`R_a=O_a/I_a`$ be a finite quotient of size $`N_a`$. A unit ideal gives the trivial reading. For independent fair bits $`U=(U_i)_{i=1}^n`$ define

~~~math
 Z(U)=\left(\sum_i U_i\zeta_a^{j_i}\bmod I_a\right)_{a\mid t}.
~~~

Let $`X(U)`$ be any observation of the same bits with $`Y`$ possible values. For example take the ordinary sum $`\sum_i U_i x^{i-1}`$ at a prime-field multiplier $`x`$. Use natural logarithms and put

~~~math
 c=1/4,\qquad V=\ln N_t+
        \sum_{\substack{a\mid t\\a\lt t}}\min\{c\varphi(a),\ln N_a\}.
~~~

**Theorem.** Suppose $`V\ge\delta t`$ for a fixed $`\delta>0`$, and let $`U'`$ be an independent copy of $`U`$. There exists an explicit $`b=b(\delta)>0`$ such that

~~~math
 \Pr[Z(U)=Z(U')]\le e^{-bn},\qquad
 Y\ge e^{bn}\Pr[Z(U)=Z(U')\mid X(U)=X(U')].
 \tag{1}
~~~

All indices may have prime factors dividing $`t`$. At a given rational prime the readings can come from any number of orders with the same prime-to-characteristic part. In particular exact determination of the joint reading by the original endpoint implies exponential ordinary growth. Even a conditional agreement probability $`e^{-o(n)}`$ suffices. The preceding simultaneous result assumed coprimality for contributions from distinct orders. [Earlier simultaneous and single-order estimates](ordinary-subset-growth-from-simultaneous-reductions-at-one-primitive-order.md)

## Selecting compatible prime-power quotients

Cap the primitive term as well and write $`W=\sum_{a\mid t}\min(c\varphi(a),\ln N_a)`$. Factor $`N_a=\prod_\ell N_{a,\ell}`$ into its positive prime-power parts, using $`N_{a,\ell}=1`$ for absent primes. The corresponding primary quotient $`R_{a,\ell}`$ is the $`\ell`$-primary factor of the finite ring $`R_a`$. Assign it weight

~~~math
 w_{a,\ell}=\min(c\varphi(a),\ln N_a)
                   \frac{\ln N_{a,\ell}}{\ln N_a},
~~~

and assign zero at $`N_a=1`$. The weights sum to $`W`$.

For fixed $`\ell`$, write $`h=v_\ell(t)`$. Partition the divisors as chains $`v\ell^j`$ for $`v\mid t/\ell^h`$ and $`0\le j\le h`$. Retain one quotient of greatest weight $`m_v`$ per chain and omit chains of weight zero. Its entire chain has capacity $`C_v=c\varphi(v)\ell^h`$ because the sum of the totients on that chain is $`\varphi(v)\ell^h`$. The last $`L`$ terms have total weight at most $`Lm_v`$, and the earlier terms have total capacity at most $`C_v/\ell^L`$ (zero if $`L>h`$). Taking $`L=\lceil\log_\ell(C_v/m_v)\rceil`$ bounds the whole chain weight by $`m_v(2+\log_\ell(C_v/m_v))`$.

Write $`M_\ell=\sum_v m_v`$ and $`M=\sum_\ell M_\ell`$. Jensen's inequality for $`\ln`$ with weights $`m_v/M_\ell`$, and $`\sum_v C_v=ct`$, give

~~~math
 \sum_a w_{a,\ell}\le
       M_\ell\bigl(2+\log_\ell(ct/M_\ell)\bigr)
~~~

when $`M_\ell>0`$. For $`M>0`$ put $`u_\ell=M_\ell/M`$ at the positive terms. The inequality $`u\ln(1/(u\ell^2))\le1/(\mathrm e\ell^2)`$ gives

~~~math
 \sum_\ell\frac{u_\ell\ln(1/u_\ell)}{\ln\ell}
 \le 2+\frac{1}{\mathrm e\ln 2}\sum_{k\ge 2}k^{-2}<3.
~~~

As $`M\le W\le ct`$, summing over primes yields

~~~math
        W\le M\bigl(5+\log_2(ct/M)\bigr).                         \tag{2}
~~~

If $`W\ge\eta t`$ for $`0<\eta\le c`$, then $`M/t\ge\eta/[2(5+\log_2(c/\eta))]`$. Indeed the right side of (2) increases with $`M`$ on this range. For $`L_0=5+\log_2(c/\eta)\ge5`$, substituting $`M=\eta t/(2L_0)`$ gives a value at most $`\eta t`$, since $`\log_2(2L_0)\le L_0`$.

## Determinants of the simultaneous kernel

Let $`K\subseteq\mathbb Z^t`$ be the full-cycle kernel of all readings, and write $`\mu(K)`$ for the minimum of $`\ln\mathop{\mathrm{covol}}(H)/\mathop{\mathrm{rank}}(H)`$ over nonzero sublattices $`H`$ of $`K`$. We claim

~~~math
                           \mu(K)\ge M/(3t).                        \tag{3}
~~~

Cyclic shift preserves $`K`$. The sublattice of maximal rank attaining the minimum has an invariant rational span, by determinant submodularity and saturation. Such a span selects a nonempty set $`E`$ of divisor orders. Put $`B=\prod_{a\in E}\Phi_a`$, $`A=(T^t-1)/B`$ and $`e=\deg B`$. The integer points of the span are $`AF`$ with integral $`\deg F<e`$ and their Euclidean covolume is $`D=|\mathop{\mathrm{Res}}(A,B)|^{1/2}`$. If $`t\notin E`$, they are native relations at $`\zeta_t`$, so $`\ln D\ge ce`$. If $`t\in E`$, their primitive orthogonal complement consists of native relations and has the same covolume, so $`\ln D\ge c(t-e)`$. [Invariant spans, complementary covolumes and the native bound](ordinary-subset-growth-from-simultaneous-reductions-at-one-primitive-order.md#the-exact-minimum-determinant-at-a-finite-quotient)

Let $`S_E`$ be the sum of selected weights whose orders belong to $`E`$. Polynomial evaluation on the $`F`$ surjects simultaneously onto their selected primary quotients. To see this, fix $`\ell`$. The retained indices at $`\ell`$ have distinct prime-to-$`\ell`$ parts $`v`$. Modulo $`\ell`$, the factors $`\Phi_{v\ell^j}`$ have roots of exact order $`v`$ and are pairwise coprime for distinct $`v`$. Their pairwise resultants are therefore invertible modulo $`\ell^k`$ for every $`k`$. Choose $`k`$ large enough to annihilate the selected $`\ell`$-primary rings. Polynomial CRT modulo $`\ell^k`$ now gives every tuple, by surjectivity at each individual cyclic ring. Combine the polynomials coefficientwise by CRT across the finitely many rational primes and reduce by the monic $`B`$ to degree below $`e`$.

Multiplication by $`A`$ in an individual selected factor shrinks its image size by at most the $`\ell`$-part of $`|\mathop{\mathrm{Res}}(A,\Phi_a)|`$. Indeed its cokernel is a quotient of $`O_a/A(\zeta_a)O_a`$ and is $`\ell`$-primary. Surjectivity before multiplication allows the losses to be multiplied. Each pair $`(a,\ell)`$ occurs at most once, so their total logarithmic loss is at most $`\ln|\mathop{\mathrm{Res}}(A,B)|=2\ln D`$. The image log size is at least $`S_E-2\ln D`$ because each retained factor's log size dominates its assigned weight.

Writing $`H_E`$ for the joint kernel inside this span, its log covolume is therefore at least $`\max(\ln D,S_E-\ln D)\ge S_E/2`$. If $`t\in E`$, also $`\ln\mathop{\mathrm{covol}}(H_E)\ge c(t-e)\ge M-S_E`$ since the total weight assigned at order $`a`$ is at most $`c\varphi(a)`$. Together these give $`\ln\mathop{\mathrm{covol}}(H_E)\ge M/3`$, and $`e\le t`$. When $`t\notin E`$ the native bound already gives $`\ln\mathop{\mathrm{covol}}(H_E)/e\ge c`$. This proves (3).

For an explicit determinant bound from $`V\ge\delta t`$, let $`\eta=\min(c,\delta/2)`$ and set

~~~math
          \alpha=\frac{\eta}{6(5+\log_2(c/\eta))}.
~~~

If $`\ln N_t\ge\delta t/2`$, the unrestricted single-order formula gives $`\mu(K)\ge\min(c,\delta/4)\ge\alpha`$. Otherwise $`W\ge\delta t/2`$, so (2) and (3) give $`\mu(K)\ge\alpha`$. Zero padding embeds every sublattice of the masked kernel isometrically into $`K`$. The same determinant bound holds on the $`n`$ chosen sites. [Single-order inequality with ramification](ordinary-subset-growth-from-simultaneous-reductions-at-one-primitive-order.md#the-exact-minimum-determinant-at-a-finite-quotient)

If $`X`$ determines $`Z`$ exactly, the stronger binary support estimate from the same determinant bound gives, for $`0<\delta\le c`$,

~~~math
 \frac{\ln Y}{n}\gg\frac{\alpha}{1+\ln\ln(4/\alpha)}
 \gg\frac{\delta}{(1+\ln(1/\delta))(1+\ln\ln(4/\delta))}.
~~~

Consequently if $`g=(\ln Y)/n\to0`$, the total $`V/t`$ of all determined readings, uniformly over all periods and ideals, is $`O(g\ln(1/g)\ln\ln(1/g))`$. Indeed the first inequality forces $`V/t\to0`$ by applying it at each fixed threshold. Taking $`\delta=V/t`$ when $`g<\delta\le c`$ bounds both denominators by their values at $`g`$. The case $`\delta\le g`$ satisfies the claim directly. [Binary support from minimum determinant, equation (1)](../2026-12-15/ordinary-subset-counts-from-the-minimum-determinant-of-relations.md)

## Fair-word collisions

For the full-rank masked kernel $`L\subseteq\mathbb Z^n`$, take

~~~math
 m=\left\lceil\frac{\max(144,2\mathrm e\, e^{2\alpha}\ln(4/\alpha))}{\pi}\right\rceil,
 \qquad s=\sqrt{\pi m},\qquad b=\alpha/(2m).
~~~

Put $`C_Z=\Pr[Z(U)=Z(U')]`$. In $`m`$ independent pairs of fair words, agreement in every pair implies agreement of their total readings. The character formula on $`\mathbb Z^n/L`$ therefore gives

~~~math
 C_Z^m\le\frac{1}{\det L}
   \sum_{v\in L^*/\mathbb Z^n}\prod_{i=1}^n|\cos(\pi v_i)|^{2m}
 \le\frac{1}{\det L}\sum_{v\in L^*}e^{-m\pi^2\|v\|^2}
 =\frac{\rho_s(L)}{s^n},
~~~

where $`\rho_s(L)=\sum_{w\in L}e^{-\pi\|w\|^2/s^2}`$. The second inequality uses representatives in $`[-1/2,1/2)^n`$ and $`\ln\cos z\le-z^2/2`$ for $`|z|<\pi/2`$. The equality is Poisson summation. The stable-lattice Gaussian estimate with $`\mu(L)\ge\alpha`$ gives $`\rho_s(L)/s^n\le e^{-\alpha n/2}`$ at the chosen $`s`$. This proves the first inequality of (1). [Gaussian estimate with the explicit scale](../2026-12-15/ordinary-subset-counts-from-the-minimum-determinant-of-relations.md#gaussian-masses-of-the-successive-lattice-quotients) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238v2#page=19)

Finally $`\Pr[X(U)=X(U')]\ge 1/Y`$ by Cauchy–Schwarz. Multiplication by the conditional probability in (1) gives a joint collision probability at most $`C_Z`$, proving the claim. Alternatively suppose each of the $`Y`$ endpoints has a list of at most $`k`$ predicted readings and the true reading belongs to its list with probability $`\sigma`$. The union has at most $`kY`$ entries, so $`\sigma^2\le kY C_Z`$ by Cauchy–Schwarz.

For a deterministic test at consecutive original powers, one may take $`I_a`$ generated by all original binary collision differences evaluated at $`\zeta_a`$. Where this ideal vanishes one may use any finite quotient. A uniform lower bound on $`V/t`$ for some choice of period, or sufficient conditional agreement for other large quotients, would still be needed to obtain the unrestricted prime-field assertion.
