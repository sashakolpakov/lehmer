# A rational relation between two rows at a large prime stride

## A uniform estimate on every pair of rows

Use the [prime cycle and penalty of the one-row estimate (7)](one-binary-word-at-every-reciprocal-rate-stride.md#beyond-the-reciprocal-rate). In detail, suppose the minimizing rates $`t=t_j`$ tend to zero. At $n=2^j$ take a minimizing $p,x$ as there, with $`t_{j+K}>3t/4`$, and $j$ sufficiently large. Write $D=\deg G$, $h=\ln M(G)\ge t/2$ for the polynomial at the original penalty. For every prime $q\le cn/D$ put $b=qh$. The [additional strides in (8)](one-binary-word-at-every-reciprocal-rate-stride.md#several-prime-factors-in-the-stride) work as well, with the same qualifications on the absolute constants $c,K$.

For $`1\le a<q`$ let $`L_a`$ be the maximum of

~~~math
     \frac{\ln B_I}{|I|},\qquad
     B_I=\max_{y\in\mathbb F_p}\#\left\{u\in\{0,1\}^I:
                      \sum_{i\in I}u_i x^i=y\right\}
~~~

over all nonempty masks $I\subseteq[0,n)$ using at most the two residue classes $0,a$ modulo $q$. This includes the last incomplete block. For a pair $`i<j'`$ of classes, translation by $-i$ gives the same bound with $a=j'-i$.

**Theorem.** Simultaneously on the same prime cycle, for each fixed integer $r\ge2$,

~~~math
 \boxed{\displaystyle
   \frac1{q-1}\sum_{a=1}^{q-1} L_a
       \ll_r \min\left\{\frac1q+\frac1{b^r},
              \ q^{-1+1/r}+\exp(-c_r b^{1/r})\right\}.                  \tag{1}
~~~

Here $`c_r>0`$. In particular if $b\ge q^\epsilon$ for fixed $\epsilon>0$, the **sum** of these losses over the offsets is $`O_\epsilon(1)`$. For $b$ sufficiently large and any fixed $r$, all but at most $q^{1/r}$ offsets have $`L_a\ll_r\exp(-c_r b^{1/r})`$. These statements also control the deficit of the log support per bit from $\ln 2$, since the support has size at least $`2^{|I|}/B_I`$.

The estimate concerns two rows of **one** multiplier at potentially unbounded width. The [transverse direct sums](simultaneous-direct-sums-at-many-transverse-strides.md#two-multipliers-at-one-prime) use different multipliers. We adapt the [integer sumset argument for exceptional offsets](../2026-12-14/four-exceptional-offsets-for-two-rows-of-binary-powers.md#an-integer-sumset-from-every-mixed-collision), replacing the log width of a signed relation by a cost extracted from an entire lattice. In particular we can use arbitrarily long rows without assuming that a row is dissociated.

## A determinant bound for formal relations

Let $F$ be any monic integer polynomial with nonzero constant term. Let $P$ be the monic generator over $\mathbb Q$ of the ideal of polynomials $U(T)$ for which $F(X)\mid U(X^q)$. It is integral by the root description, taking the greatest multiplicity over each preimage of a powered root. In this section take $b=\ln M(P)>0$, allowing all integers $q\ge2$. Write $`H_C=\ln M(C)`$ and use probability measure on the unit circle in all integrals.

For each $`1\le a<q`$ consider triples of nonzero integer polynomials $C,A,B$ with $A,B$ coprime over $\mathbb Q[T]$, jointly of content one, and

~~~math
      F(X)\mid C(X^q)\big(A(X^q)+X^a B(X^q)\big).
~~~

Their cost and associated rational function are

~~~math
     W=H_C+\int\ln\sqrt{|A|^2+|B|^2},\qquad R=-A/B .
~~~

Put $`v_a=\min(b/2,\inf W)`$, allowing an empty infimum of $+\infty$.

For every finite width $m$, every rank $l$ sublattice of the integral pairs of polynomials $U,V$ of degree below $m$ satisfying

~~~math
                        F(X)\mid U(X^q)+X^a V(X^q)
~~~

has determinant at least $`\exp(l v_a)`$ in the coefficient metric. We prove this assertion before counting the small $`v_a`$.

If the lattice of relations is nonzero, take a positive rank sublattice $\Gamma$ minimizing $`\lambda=(\ln\det\Gamma)/\mathop{\mathrm{rank}}\Gamma`$. The minimum exists since squared determinants are positive integers and the ranks are bounded. Suppose $`\lambda<b/2`$. For $k\ge1$ form

~~~math
              \Gamma_k=\sum_{i=0}^{k-1}T^i\Gamma,
            \qquad \ln\det\Gamma_k\le\lambda\mathop{\mathrm{rank}}\Gamma_k .
                                                                        \tag{2}
~~~

Indeed, when adjoining a shift, its intersection with the previous real span has determinant at least $e^\lambda$ to the power of its rank. The orthogonal quotient inside the shift therefore has determinant at most $e^\lambda$ to the power of the rank increase. Projecting further off the previous span can only decrease this determinant. The new lattice in the old span contains the previous one. This proves (2) by multiplication. All shifts still satisfy the divisibility.

If two vectors of $\Gamma$ are independent over $\mathbb Q(T)$, their shifts give rank at least $2k$. Projection onto the first coordinate has rank at most $m+k-1$ and integral image. Its kernel in $`\Gamma_k`$ consists of pairs $(0,V)$ with $P\mid V$, since $F(0)\ne0$. For any lattice of integral multiples of $P$, echelon a basis in order of increasing degree. Each orthogonal residual is a real multiple of $P$ with nonzero integral leading coefficient. Parseval and Jensen give norm at least $e^b$. Thus

~~~math
        (k-m+1)b\le\ln\det\Gamma_k\le 2(m+k-1)\lambda,
~~~

an impossibility as $k\to\infty$. If one coordinate vanishes identically on $\Gamma$ the same lower bound for multiples gives $\lambda\ge b$.

Consequently all basis vectors of $\Gamma$ are of the form $`C_i(A,B)`$ for one primitive pair as above, with integral $`C_i`$ by Gauss's lemma. Let $C$ be a primitive polynomial gcd of the $`C_i`$ over $\mathbb Q[T]$. Bézout gives the required divisibility for $C(A,B)$. Echelon the scalar polynomials $`C_i/C`$ by increasing degree using integral basis changes. Each orthogonal residual of the corresponding pairs is $DC(A,B)$ for some real polynomial $D$ with nonzero integral leading coefficient. Here Parseval and Jensen give

~~~math
   \ln\|DC(A,B)\|\ge\int\ln|D|+H_C+\int\ln\sqrt{|A|^2+|B|^2}
                    \ge W .
~~~

Multiplying yields $\lambda\ge W$. This proves the determinant bound, including for restrictions to arbitrary coefficient masks by zero padding.

## Exact products of short lists

For a list of triples at offsets $`a_i`$ with signs $`\sigma_i\in\{1,-1\}`$, repetitions allowed, we have

~~~math
 \sum_i W_i\lt b,\qquad \sum_i\sigma_i a_i=dq
       \quad\Longrightarrow\quad \prod_i R_i^{\sigma_i}=T^d
                        \quad\text{in }\mathbb Q(T).                    \tag{3}
~~~

For a nonempty list there are at least two terms. Write $`N_i/D_i`$ for $`R_i^{\sigma_i}`$ using $`-A_i,B_i`$ in the appropriate order. With $`d_\pm=\max(0,\pm d)`$ consider

~~~math
        \Psi(T)=\left(\prod_i C_i\right)
               \left(T^{d_-}\prod_i N_i-T^{d_+}\prod_i D_i\right).
~~~

Modulo $F(X)$ each $`C_i N_i`$ evaluated at $X^q$ is congruent to $`X^{\sigma_i a_i}`$ times $`C_i D_i`$ evaluated there. The element $X$ is invertible. Multiplying gives $F(X)\mid\Psi(X^q)$ without inverting any $`C_i`$ or $`D_i`$. Thus $P\mid\Psi$. On the circle,

~~~math
       \prod_i |N_i|+\prod_i |D_i|
                   \le\prod_i\sqrt{|A_i|^2+|B_i|^2}
~~~

by Cauchy on the first two terms and the Euclidean bound on each further term. A nonzero $\Psi$ would satisfy $`b\le H_\Psi\le\sum_i W_i<b`$. This proves (3), even for $F$ with repeated factors. In particular each offset with cost below $b/2$ has only one such rational function.

We will use two ways of retaining the offsets. First, the integer $`a-q\,\mathop{\mathrm{ord}}_0 R`$ reduces to $a$ modulo $q$. By (3) any signed sum of offsets vanishing modulo $q$ vanishes as a sum of these integers if the total cost is below $b$. In particular

~~~math
         v_a\ge b/\mathop{\mathrm{ord}}_{\mathbb Z/q}(a).
~~~

Indeed a smaller cost repeated up to the additive order would force the lifted integer to be zero. If $`E_v=\{a:1\le a<q,\ v_a<v\}`$ and $2kv\le b$ for a positive integer $k$, choose triples with $`W_a<v`$ and adjoin the zero offset with integer lift zero. The $k$-fold integer sumset projects injectively modulo $q$ and has size at least $`1+k|E_v|`$ by addition in $\mathbb Z$. Thus

~~~math
                         |E_v|\le(q-1)/k.                            \tag{4}
~~~

Second, write $`\mathcal U=\mathbb Q(T)^\times/\{\pm T^j:j\in\mathbb Z\}`$ additively. For $2v\le b$ the map $`a\mapsto [R_a]`$ on $`E_v`$ is injective and avoids zero. Indeed if $`R_a=\pm T^j R_{a'}`$ for distinct offsets, the two congruences imply that $F(X)$ divides

~~~math
       (C_a C_{a'} B_a B_{a'})(X^q)\big(X^a\mp X^{qj+a'}\big)
~~~

in the Laurent ring. The binomial has only roots of unity. The full nontorsion part of $P$ therefore divides $`C_a C_{a'} B_a B_{a'}`$ by the maximum multiplicity rule. It has log measure $b$, while the product has log measure at most $`W_a+W_{a'}<b`$. The same proof with just $`C_a B_a`$ excludes a monomial $\pm T^j$. Put $`R_0=1`$. By (3) the number of distinct sums of $k$ members of

~~~math
                  Y=\{[R_a]:a\in E_v\cup\{0\}\}
~~~

is at most $q$ whenever $2kv\le b$, since sums agreeing modulo $q$ have the same image in $\mathcal U$.

## A lower bound for the height of a nonzero class

For $R=U/V$ in lowest terms, with integral numerator and denominator jointly of content one, put

~~~math
              J([R])=\int\ln\max(|U|,|V|).
~~~

Powers of $T$ and signs do not affect $J$. It is subadditive on $\mathcal U$, since cancelling an integral common factor from a product removes nonnegative log measure. Also $`J(mz)=|m|J(z)`$ for integers $m$ since powers preserve coprimality and joint content. The group $\mathcal U$ is free abelian by unique factorization, keeping rational prime factors as well as irreducible polynomial factors other than $T$. We claim

~~~math
       z\ne0\quad\Longrightarrow\quad
                J(z)\ge c_*=\ln\big((1+\sqrt{17})/4\big)>0.            \tag{5}
~~~

Strip any powers of $T$ from $U,V$ and choose signs so their constant terms are positive. If either constant is at least two then Jensen suffices. Otherwise they both equal one, and there is a first degree $m\ge1$ at which they differ. On the circle $`g=\ln\max(|U|,|V|)`$ is continuous since $U,V$ have no common root. Take the harmonic extension of $g$ to the disk and exponentiate it plus $i$ times its harmonic conjugate normalized to vanish at zero. The resulting zero-free analytic function $Z$ has $Z(0)=e^{J(z)}$ and modulus extending continuously to $e^g$ on the circle. Hence $U/Z,V/Z$ are bounded by one. They have common constant $w=e^{-J(z)}$, and their coefficients at degree $m$ differ by at least $w$ in absolute value.

For either function, averaging its rotations through the $`m`$th roots of unity gives a bounded function of the $`m`$th power of the argument. Schwarz–Pick at zero in this new variable bounds the coefficient at degree $m$ of the original function by $1-w^2$. Thus $w\le2(1-w^2)$, proving (5).

## Two counts for the exceptional set

Every $y\in Y$ has $J(y)\le v$. Choose an integer $`L>1+2v/c_*`$. For any integer $r\ge2$ we have

~~~math
      2v(1+L+\cdots+L^{r-1})\le b
          \quad\Longrightarrow\quad
                   (1+|E_v|)^r\le q .                                 \tag{6}
~~~

Indeed all sums $`\sum_{i=0}^{r-1}L^i y_i`$ for $`y_i\in Y`$ are distinct. At the largest differing digit $j$ the difference has height at least $`c_* L^j`$, whereas all lower differences together have height at most $2v(L^j-1)/(L-1)$. Apply the $k$-fold sum bound for $Y$ with $k=1+L+\cdots+L^{r-1}$. Taking the least possible $L$, the premise holds for $`0<v\le c'_r b^{1/r}`$ when $b$ is sufficiently large, for a sufficiently small $`c'_r>0`$.

For another bound, take $`0<v\le c'_2\sqrt b`$ and $b$ large enough that (6) applies with two digits. Now use the sum bound for $Y$ at $k=\lfloor b/(2v)\rfloor\ge b/(4v)$. If $Y$ contains $2r$ independent elements, summing them with repetitions and padding by zeros gives

~~~math
            q\ge {k+2r\choose 2r}\ge k^{2r}/(2r)! .
~~~

Thus $`|E_v|/(q-1)\ll q^{-1/2}\ll_r (v/b)^r`$ by (6). Otherwise put $`l=\dim_{\mathbb Q}\mathop{\mathrm{span}}_{\mathbb Q}Y<2r`$, working in $\mathcal U\otimes\mathbb Q$. If $l>0$ choose a basis from $Y$ with maximal absolute determinant in any fixed coordinates. Each element of $Y$ has rational coefficients of absolute value at most one in this basis, by replacing one basis vector. Extend $J$ by rational homogeneity. Two distinct elements have some coordinate differing by at least $`c_* /(lv)`$, by (5) and subadditivity. Partitioning the coordinate cube into boxes gives $`|Y|\ll_r (1+v)^{2r-1}`$, also valid if $l=0$. Combining the two alternatives gives

~~~math
       \frac{|E_v|}{q-1}
             \ll_r \frac{(1+v)^{2r-1}}q+\left(\frac vb\right)^r
               \qquad (0\lt v\le c'_2\sqrt b).                          \tag{7}
~~~

## Returning to the binary masks

Take $F$ from [the high penalty on the original orbit](one-binary-word-at-every-reciprocal-rate-stride.md#a-high-penalty-on-the-same-orbit). At some width $w\ge n$ the minimizing relation lattice $M'$ for penalty $s=nt/D$ consists of the fitting multiples of $F$. By the one-row proof $`H_P=qh=b\le s`$ in the stated ranges. The projection of the entire modular kernel off the span of $M'$ has all rank $l$ subdeterminants at least $e^{sl}$ in the sense of lattice covolumes.

Embed a relation sublattice on the mask by zero padding at width $w$. Its kernel under this projection consists of multiples of $F$. Compression of the two rows is an isometry into the formal pair space at width $\lceil n/q\rceil$. Thus this kernel has determinant at least $`e^{v_a}`$ to the power of its rank. The image has determinant at least $e^s$ to the power of its rank. Their product is at most the original determinant since the projection contracts the orthogonal quotient. Hence every rank $l$ sublattice of the modular mask kernel has determinant at least $`e^{l v_a}`$.

In particular the modular mask kernel scaled by $`e^{-v_a}`$ is weakly stable. All differences from a fixed word in one fiber have norm at most $`\sqrt{|I|}`$. Apply the [Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) to the scaled kernel with Gaussian weight $`\exp(-C(1+v_a)\|z\|^2)`$. For absolute $`c_0>0`$ and sufficiently large absolute $C$ this gives

~~~math
   L_a\le C(1+v_a)e^{-2v_a}
             -\ln(1-\exp(-c_0 C(1+v_a)))
        \ll (1+v_a)e^{-2v_a}.                                        \tag{8}
~~~

For large $b$ use (6) at $`v=c'_r b^{1/r}`$ and the trivial bound $`L_a\le\ln2`$ on the exceptional offsets. This proves the second estimate in (1). For the first, average (8) using

~~~math
        \frac1{q-1}\sum_a (1+v_a)e^{-2v_a}
         =\int_0^\infty (1+2v)e^{-2v}\frac{|E_v|}{q-1}\,dv .
~~~

Apply (7) up to $`c'_2\sqrt b`$ and bound the tail by $`O_r(b^{-r})`$. Bounded $b$ is covered by increasing the constants. This proves (1). The estimates do not yet give a comparable bound on the entropy loss when many rows are added simultaneously.
