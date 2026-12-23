# When the two regularized limits exist

The shortest slow spans determine whether two limits exist, one using exponentials and one using triangles. Existence here requires the same limit for **every** choice of scale in a range. The value can only be zero or one. No bounded-degree hypothesis on the original multiplier is needed.

## The two limits

Fix a sufficiently small constant $w>0$. Let $n$ tend to infinity along any sequence of inputs with an $n$-bit prime $p$ and $`x\in\mathbb F_p^\times`$ of order at least $n$. For a nonempty finite set $I$ of nonnegative integers put

~~~math
    S_y(I)=\ln\left|\left\{\sum_{i\in I} b_i y^i:b_i\in\{0,1\}\right\}\right|.
~~~

Call $I$ slow at $y$ if $`S_y(I)\le w|I|`$. For every $r\ge1$ let $`L_r`$ be the least span $`\max I-\min I`$ of a slow set at $x^r$. This definition at $x^r$ allows arbitrary nonnegative integer indices. Translation preserves the count, so a minimizing set can start at zero. All slow spans are positive since $`w<\ln 2`$. Use infinity for a missing minimum. Put

~~~math
    \mathcal R_n=\{1\le r\lt n:rL_r\le n-1\},\qquad
    L=\min_{r\in\mathcal R_n} L_r,\qquad M=\lfloor n^{1/1000}\rfloor.
~~~

The constraint on $`rL_r`$ is what allows the witness to fit among the original $n$ positions.

At each input all but $O(n/M^5)$ auxiliary primes $`n<q<2n`$ are allowed. Choose any prime in this interval outside the exceptional set of the [classification of the first slow progressions, (1)–(2)](the-first-slow-progressions-at-almost-every-auxiliary-prime.md). For $`a\in\mathbb F_q^\times`$ let $`J_a`$ be the least $j$ such that some nonempty slow set at $x$ in $[0,n)$ lies modulo $q$ in a translate of $a[0,j)$. Put $`J_a=\infty`$ if there is none. In the notation of the [two regularizations](the-exact-first-slow-steps-on-a-prime-cycle.md#what-remains-after-cancelling-the-pole) put

~~~math
 \begin{aligned}
    B_n(z)&=\sum_a z^{J_a-1}, &
    \mathcal D_n(u)&=B_n(e^{-u})-2B_n(e^{-2u}),
    \\ V_n(T)&=\sum_a (1-(J_a-1)/T)_+, &
    C_n(T)&=V_n(2T)-2V_n(T).
 \end{aligned}
~~~

Omit infinite first lengths. We use the classification only through $`J_a\le M`$. In this range the steps are exactly $`a=\pm r/m`$ with $`r\in\mathcal R_n`$, $m\ge1$, $`(r,m)=1`$ and $`mL_r\le M-1`$, at first length $`1+mL_r`$. In particular

~~~math
    B_n(z)\equiv 2\sum_{r\in\mathcal R_n}\sum_{h\mid r}
          \mu(h)\frac{z^{hL_r}}{1-z^{hL_r}}\pmod{z^M},               \tag{1}
~~~

where $\mu$ is the Möbius function.

**Theorem.** Put $\delta=1/1000$. The following statements are equivalent for each real $b$.

* $`\mathcal D_n(u_n)\to b`$ for every $`u_n\to0`$ with $`\limsup \ln(1/u_n)/\ln n<\delta`$.
* $`C_n(T_n)\to b`$ for every $`T_n\to\infty`$ with $`\limsup \ln T_n/\ln n<\delta`$.

Their common value and existence are determined as follows.

~~~math
 \boxed{\begin{aligned}
        b=1 &\quad\Longleftrightarrow\quad L=O(1),
        \\ b=0 &\quad\Longleftrightarrow\quad \liminf_{n\to\infty}\frac{\ln L}{\ln n}\ge\delta .
 \end{aligned}}                                                       \tag{2}
~~~

Use $\ln\infty=\infty$. In all other cases neither limit exists in the stated sense. The conclusions are uniform over the allowed choices of $q$. In the first case the triangular difference is eventually **exactly one** and the unweighted difference in (7a) is **exactly two** for $T=\lfloor\ln\ln n\rfloor!$, even if the minimizing physical stride $r$ tends to infinity.

## One algebraic lift for the short spans

The main point is the case $L\le C$ for a fixed integer $C$. We work on any such subsequence and call $`r\in\mathcal R_n`$ short if $`L_r<M`$. For large $n$ there is a short $`r_0`$ attaining $L$.

Put $`u_0=\ln\sqrt2`$. On a set $A\subseteq[0,n)$ denote by $`B_{u_0}(A)`$ the minimum of

~~~math
       \ln\det\Lambda+u_0(|A|-\mathop{\rm rank}\Lambda)
~~~

over sublattices of the integer relations among the $x^i$ for $i\in A$, with covolume in their span and $\det 0=1$. For every slow $A$ the [comparison and covering inequalities](the-sharp-abel-constant-after-shuffling-and-erasing.md#reducing-the-set-of-possible-witnesses) give

~~~math
         B_{u_0}(A)\le48w|A|,\qquad B_{u_0}([0,n))\le96wn .
~~~

There is such an $A$ by scaling a translated witness for $`r_0`$ by $`r_0`$. Choose $w$ small enough for the [common lift (2)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) and for $`48w<u_0`$. The order assumption on $x$ is part of that lift theorem. It gives a single nontorsion algebraic unit $\alpha$ reducing to $x$, with the same lattice costs at $`u_0`$ on every subset of the original word.

For each short $r$ put $`\beta_r=\alpha^r`$, $`d_r=\deg\beta_r`$ and $`H_r=\ln M(\beta_r)`$, where $M(\cdot)$ denotes Mahler measure. Apply this common lift to $A=rI$ with $I$ realizing $`L_r`$ and starting at zero. The relation lattice at $\alpha$ on $A$ is exactly the relation lattice at $`\beta_r`$ on $I$ under relabeling. A minimizing lattice has positive rank $k$ and log covolume at most $48wk$, because $`48w<u_0`$. A nonzero relation has degree at most $`L_r`$, and the [Jensen inequality for lattice slopes (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit) bounds the log covolume below by $`kH_r`$. Hence

~~~math
                    d_r\le L_r,\qquad H_r\le48w.                     \tag{3}
~~~

Every binary equality at $x^r$ of span at most $M$ now holds at $`\beta_r`$ and conversely. Indeed translate all positions to start at zero. A signed difference nonzero at $`\beta_r`$ has absolute norm at most

~~~math
                (M+1)^{d_r} e^{MH_r}=\exp(o(n))\lt p.
~~~

If it vanished after reduction its nonzero norm would be divisible by $p$. This follows, for instance, by taking the resultant with the monic minimal polynomial of $`\beta_r`$, which reduces to a polynomial vanishing at $x^r$. The converse follows by reduction. Thus $`L_r`$ is also the intrinsic least slow span at $`\beta_r`$ for every short $r$. This uses no assertion about all binary equalities at width $n$.

In particular $`\beta_0=\beta_{r_0}`$ belongs to a finite list depending only on $C$. A slow set of span at most $C$ has fewer sums than binary words since $`w<\ln 2`$. A nonzero difference gives one of finitely many signed polynomials of degree at most $C$.

## Taking roots of the fixed finite list

Write $`K_0=\mathbb Q(\beta_0)`$ and $`E=K_0(\mu_\infty)`$, adjoining all roots of unity. We use the following elementary fact. If $`\beta^b=\beta_0^a`$ for positive coprime integers $a,b$, and $s=[E(\beta):E]$, then

~~~math
           s\mid b,\qquad \beta^s\in E,\qquad b/s=O_C(1).           \tag{4}
~~~

Indeed the extension is Galois, since all roots of the binomial are in it. The map sending an automorphism to its multiplier on $\beta$ embeds the group into the group of $`b`$th roots of unity. This proves the first two assertions. Put $e=b/s$ and $\psi=\beta^s$, so $`\psi^e=\beta_0^a`$.

Write $`\mu_e`$ for the group of $`e`$th roots of unity. The Galois group of $`E/K_0`$ is abelian by restriction to the cyclotomic extension of the rationals. For each automorphism $\sigma$ let $`\xi_\sigma=\sigma(\psi)/\psi`$ and choose an integer $`A_\sigma`$ giving its action by powering on $`\mu_e`$. Commutativity gives

~~~math
              \xi_\sigma^{A_\tau-1}=\xi_\tau^{A_\sigma-1}.
~~~

Let $`m=\gcd(e,\{A_\tau-1\}_\tau)`$. Then $`\mu_m\subseteq K_0`$, so $m$ is bounded on the fixed finite list of fields. Write $m$ as an integer combination of $e$ and finitely many $`A_\tau-1`$. Applying the same combination to the displayed identities gives $`\xi_\sigma^m=\xi^{A_\sigma-1}`$ for every $\sigma$ with a single $`\xi\in\mu_e`$. Explicitly $\xi$ is the product of the corresponding powers of $`\xi_\tau`$. Thus $z=\psi^m/\xi$ lies in $`K_0`$ and $`z^e=\beta_0^{am}`$. Since $(a,e)=1$, choose integers $j,l$ with $aj+el=1$. Then $`y=z^j\beta_0^{ml}\in K_0`$ satisfies $`y^e=\beta_0^m`$.

This $y$ is a nontorsion unit. Its degree is at most $C$ and its absolute logarithmic height is $m/e$ times that of $`\beta_0`$, by taking logs of the expanding moduli over the embeddings of $`K_0`$ and dividing by the degree. The resulting heights are bounded above and bounded away from zero. Indeed there are only finitely many units of bounded degree and bounded height by the elementary symmetric coefficient bounds, and a unit of height zero is torsion by applying finiteness to all of its powers. This proves (4).

## Reducing to finitely many sets of fractions

For each short $r$ write $`r/r_0=a/b`$ in lowest terms. Use (4) with $`\beta=\beta_r`$. Since $`d_r\ge s`$ and the height of $`\beta_r`$ equals $a/b$ times that of $`\beta_0`$, we have

~~~math
          48w\ge H_r
            = d_r\,\frac{a}{b}\frac{H_{r_0}}{d_{r_0}}
            \ge \frac{a}{b/s}\frac{H_{r_0}}{d_{r_0}} .
~~~

Consequently $a$ is bounded in terms of $C,w$. Constants below can depend on both.

Take a translated set $I$ realizing $`L_r`$. Every equality on $I$ at $`\beta_r`$ splits by exponent modulo $s$. Indeed $`1,\beta_r,\ldots,\beta_r^{s-1}`$ are independent over $E$ and $`\beta_r^s\in E`$. Thus the log support is the sum of the log supports on the nonempty classes, and at least one class is slow. Within that class subtract its first index and divide all indices by $s$. The resulting set is slow at $`\beta_{rs}`$ and has span at most $`L_r/s`$. Reducing modulo $p$ cannot increase the count. Therefore

~~~math
                L_{rs}\le L_r/s,\qquad rsL_{rs}\le rL_r\le n-1 .
~~~

In particular $rs\le n-1$ since its span is positive. In the reverse direction, multiplying the positions of a witness at $x^{rs}$ by $s$ gives $`L_r\le sL_{rs}`$ directly in the prime field. We have proved that $c=rs$ is short and

~~~math
                L_r=sL_c,\qquad c/r_0=a/(b/s).                       \tag{5}
~~~

Let $\mathcal C$ collect the distinct indices $c$ obtained this way. It contains $`r_0`$ and its size is bounded. Each ratio $`c/r_0`$ has bounded numerator and denominator. Also $`\beta_c^{b/s}=\beta_0^a`$, so the possible $`\beta_c`$ form a fixed finite list. By (3) and the norm comparison, $`L_c`$ is the intrinsic least slow span at $`\beta_c`$. Thus the $`L_c`$ are bounded as well.

For $`1\le t<M`$ the classification and (5) give the exact set identity

~~~math
    \{a:J_a-1\le t\}
       =\bigcup_{c\in\mathcal C}
         \{\pm c/m\bmod q:m\ge1,\ mL_c\le t\}.                      \tag{6}
~~~

In fact a classified step $\pm r/j$ equals $\pm c/(sj)$ and $`sjL_c=jL_r`$. Conversely the physical positions of a witness for $c$ fit in the word by $`cL_c\le n-1`$. At step $c/m$ they occur at times $mi$ for the indices $i$ of the witness translated to start at zero. The negative step works by reversal. No coprimality condition is needed on the right side of (6).

After dividing by $`r_0`$ modulo $q$, any equality among these signed fractions holds over the rationals for sufficiently large $n$. Indeed the cross differences after clearing the bounded denominators of $`c/r_0`$ are $`O_{C,w}(M)<q`$. For any nonempty subset $A\subseteq\mathcal C$ put

~~~math
       g_A=\gcd_{c\in A}c,\qquad
       k_A=\max_{c\in A}(c/g_A)L_c .
~~~

All $`k_A`$ are bounded, since clearing the common bounded denominator of the ratios $`c/r_0`$ gives a tuple of bounded integers proportional to the $c$. The intersection indexed by $A$ consists of $`\pm g_A/m`$ with $`mk_A\le t`$. Indeed equality of positive fractions requires denominators proportional to the $c$, and the primitive integer vector of those proportions is $`(c/g_A)_{c\in A}`$. Thus inclusion and exclusion in (6), followed by first differences, yields

~~~math
       B_n(z)\equiv 2\sum_{\varnothing\ne A\subseteq\mathcal C}
               (-1)^{|A|+1}\frac{z^{k_A}}{1-z^{k_A}}
                              \pmod{z^M}.                            \tag{7}
~~~

In particular a single bounded first span gives bounded periods even if the original indices used in (1) are unbounded.

## Passing between the limits

Still assuming $L\le C$, the coefficients of the rational expression in (7) are uniformly bounded. The coefficient sum of the finite polynomial $`B_n`$ is at most $`q-1<2n`$. Thus

~~~math
 \mathcal D_n(u)=
     2\sum_{\varnothing\ne A\subseteq\mathcal C}
         \frac{(-1)^{|A|+1}}{e^{uk_A}+1}
          +O_{C,w}\big((n+1/u)e^{-Mu}\big)
                  \qquad (0\lt u\le1).
~~~

Here we used $`1/(e^x-1)-2/(e^{2x}-1)=1/(e^x+1)`$. The error tends to zero since $Mu/\ln n\to\infty$ on the indicated scales. The sum tends to one since $\mathcal C$ is nonempty and its size and the $`k_A`$ are bounded.

For $T\to\infty$ with $`2T<M`$ we have $`C_n(T)=1+O_{C,w}(1/T)`$. Indeed apply to each term of (7) the elementary identity

~~~math
   \sum_{j\ge1}(1-jk/T)_+
       =\frac{T}{2k}-\frac12+
          \frac{k}{2T}\{T/k\}(1-\{T/k\}),
~~~

where braces denote fractional part. The linear terms cancel and the constant terms sum to one by inclusion and exclusion. If $T$ is a multiple of every $`k_A`$ the error is exactly zero. The factorial in the theorem is eventually such a multiple and is $n^{o(1)}$. At these multiples even the weights can be dropped. Write $`N_q(T,w)=\#\{a:J_a\le T\}`$. Each term of (7) counts $`T/k_A-1`$ positive multiples of $`k_A`$ strictly below $T$, before applying its factor $`2(-1)^{|A|+1}`$. Subtract at the two lengths to obtain the [unweighted difference (9a)](the-exact-first-slow-steps-on-a-prime-cycle.md#what-remains-after-cancelling-the-pole) also in this setting,

~~~math
                   N_q(2T,w)-2N_q(T,w)=2.                           \tag{7a}
~~~

## The Tauberian implication up to the cutoff

Put $X=M/\ln n$ and first consider the larger ranges

~~~math
                  u\to0,\quad uX\to\infty,\qquad
                  T\to\infty,\quad T=o(X).                          \tag{8}
~~~

The proof for bounded $L$ applies throughout (8). We show that if the Abel difference tends to a common finite limit for every such $u$, then the triangular difference tends to the same limit for every such $T$.

By the classification,

~~~math
            \min(L,M)=\min\left(M,\min_a(J_a-1)\right).              \tag{9}
~~~

Indeed denominator one gives a step attaining $L$ if $`L<M`$. Suppose along a subsequence that $L\to\infty$ and $L=o(X)$. On this subsequence (9) makes $L$ the first exponent in $`B_n`$. All terms of $`\mathcal D_n(2/L)`$ are nonnegative and

~~~math
       \mathcal D_n(2/L)\ge e^{-2}(1-2e^{-2}).
~~~

For any fixed $A>2$ we have term by term

~~~math
        0\le\mathcal D_n(A/L)
             \le\frac{e^{2-A}}{1-2e^{-2}}\,\mathcal D_n(2/L).
~~~

Both scales satisfy (8), so they cannot have the same finite limit for all $A$. The analogous obstruction for the triangular difference follows from $`C_n(2L/5)=0`$ and $`C_n(3L/4)\ge1/3`$, using a first term. Scales chosen on a subsequence can always be extended by taking $T=\sqrt X$ or $u=1/\sqrt X$ elsewhere.

On a subsequence with $L\ge cX$ for some fixed $c>0$, (9) implies $`C_n(T)=0`$ eventually for each $T$ in (8). Also $`\mathcal D_n(1/\sqrt X)\to0`$ by the bound $6n\exp(-c\sqrt X)$ for large $n$. Thus a common limit on the whole Abel range would have to be zero there.

These cases are exhaustive after passing to subsequences. Indeed an unbounded sequence of first spans has a subsequence tending to infinity, and there one may pass further to get $L=o(X)$ or $L\ge cX$. A bounded subsequence forces both limits to be one if they exist. It follows that each of the two limits on its full range in (8) exists with value one exactly when $L=O(1)$. The triangular limit is zero exactly when $\liminf L/X>0$. If the Abel limit is zero the same lower bound on $L/X$ is necessary, proving the Tauberian implication.

There is a precise additional test for the zero Abel limit on (8). Write $`U_n(t)=\#\{a:J_a-1\le t\}`$. Along with $\liminf L/X>0$ it is necessary and sufficient that for some constant $K$ and all large $n$,

~~~math
           U_n(jX)\le e^{Kj}\qquad(j=1,2,\ldots).                   \tag{10}
~~~

In fact (10) is equivalent to $`B_n(e^{-A/X})=O(1)`$ for some fixed $A>0$. For one direction use the contribution up to $jX$, and for the other sum in intervals of length $X$ taking $A>K$. Under the lower bound $L\ge cX$, (9) gives

~~~math
       0\le B_n(e^{-u})\le e^{-c(uX-A)} B_n(e^{-A/X})
                       \qquad (uX\ge A)
~~~

for large $n$, proving sufficiency. If no fixed $A$ works, take successively $A=j$ and choose $`n_j`$ strictly increasing with $`X_{n_j}>j^2`$ and $`B_{n_j}(e^{-j/X_{n_j}})>j`$. On these scales the Abel difference is at least $1-2e^{-cj}$ times this last quantity. This contradicts convergence to zero on (8).

## The equivalence for scales of exponent below the cutoff

We now prove (2). If $\liminf \ln L/\ln n\ge\delta$, take any scale in the theorem and choose $`\lambda<\lambda'<\delta`$ such that $1/u\le n^\lambda$ or respectively $T\le n^\lambda$ eventually. Every finite exponent in $`B_n`$ is at least $n^{\lambda'}$ eventually by (9). The triangular difference therefore vanishes, and the Abel difference is bounded in absolute value by $6n\exp(-n^{\lambda'-\lambda})$.

If $L$ is unbounded and $`\liminf\ln L/\ln n<\delta`$, first consider the case $L\to\infty$. There is a subsequence with $L\le n^\lambda$ for some fixed $`\lambda<\delta`$. The incompatible scales proportional to $L$ in the preceding proof are now admissible in the theorem, using reciprocal lengths for the Abel test. If $L$ does not tend to infinity, a bounded subsequence forces the limit one. On a further subsequence with $L\to\infty$ we either have the same obstruction at a smaller exponent or $\liminf\ln L/\ln n\ge\delta$ there, forcing zero. This proves the claimed equivalence.

The criterion leaves open whether the bounded-span case can be excluded for all sufficiently small fixed rates. By the [fixed-unit construction (10)](the-exact-first-slow-steps-on-a-prime-cycle.md#the-implication-for-uniform-growth), failure of uniform exponential growth would give inputs in that case at every sufficiently large bit length for each such rate.
