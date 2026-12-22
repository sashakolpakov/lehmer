# Small primes and Frobenius on the blocks of a degree record

Write $J=\ln d$, $L=\ln J$ and $`X_0=J^2/L`$. Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with no torsion quotients between distinct conjugates. Suppose

~~~math
                  H=\ln M(\alpha)\le C(L/J)^3                         \tag{1}
~~~

for fixed $C$ and sufficiently large $d$. The hypothesis on conjugates is automatic for a [strict degree record](mixed-radicals-of-distinct-small-degree-records.md#arithmetic-inputs).

For **every** intermediate field $\mathbb Q\subseteq E\subseteq\mathbb Q(\alpha)$ of degree $t$, write $`r_p(E)`$ for the number of unramified degree-one primes of $E$ above $p$. For $`0<\delta\le1`$ we have

~~~math
 \boxed{\displaystyle
 \sum_{\substack{p\le c\delta^4 t X_0\\r_p(E)\ge\delta t}}
                    \left(\frac{r_p(E)}t\right)^2
                            \ll_C \frac{J^2}{L^2}.}                   \tag{2}
~~~

Here $c>0$ depends only on $C$. In particular the number of primes splitting completely in $E$ up to $`ctX_0`$ is $`O_C(J^2/L^2)`$, with no error term depending on its discriminant. If a block contains two conjugates representing distinct lines, the [pair bound (3)](mixed-radicals-of-distinct-small-degree-records.md#arithmetic-inputs) gives $`t\ll_C J^{26}`$, since their joint degree is at most $d^2/t$. The estimate (2) itself does not require this last condition or an upper bound on $t$.

We give a stronger form that also excludes excessive concentration of the permutations at primes with no fixed blocks.

## A transition statistic

Partition the conjugates into $t$ blocks $B$, each of size $b=d/t$, by restriction of the embeddings to $E$. Let $G$ be the Galois group of the normal closure of $\mathbb Q(\alpha)$. For each orbit $O$ of $G$ on ordered pairs $(B,D)$ of blocks, put $`a_O=|O|/t`$. This counts partners of each first block and also partners of each second block.

Fix a prime of the normal closure above $p$, its inertia group $I$ and an element $\sigma$ of the decomposition group inducing the $`p`$th power map on the residue field. Use only blocks $D$ fixed individually by $I$. Put

~~~math
   f_{p,O}=\frac1t\#\{D: ID=D,\ (\sigma D,D)\in O\},\qquad
   \eta_p=\sum_O\frac{f_{p,O}^2}{a_O}.
~~~

These quantities are independent of the choices. We have $`0\le\eta_p\le1`$. For the diagonal orbit the fraction is $`r_p(E)/t`$, since the blocks are the embeddings of $E$ and the fixed embeddings of the decomposition group are exactly the embeddings into $`\mathbb Q_p`$. In particular $`\eta_p\ge(r_p(E)/t)^2`$. A Galois-equivariant permutation of the blocks also has a graph orbit of valency one, so agreement with any such permutation on $\delta t$ inertia-fixed blocks gives $`\eta_p\ge\delta^2`$. The permutation may depend on $p$.

For $`0<\theta\le1`$ we prove

~~~math
 \boxed{\displaystyle
          \sum_{\substack{p\le c\theta^2 t X_0\\ \eta_p\ge\theta}}
                       \eta_p\ll_C J^2/L^2.}                         \tag{3}
~~~

This gives (2) with $\theta=\delta^2$.

## Applying the power comparison separately on each block

For each block $D$ and positive integer $m$ put
$`Q_{D,m}(Z)=\prod_{z\in D}(Z-z^m)`$ and $`h_D=\sum_{z\in D}\ln^+|z|`$.
Use the vectors $`v_{D,m}`$ of the [finite Fourier pairing (2)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) for $`Q_{D,m}`$ with the common denominator $d$ and cutoff $K=\lceil dJ^{10}\rceil$. Explicitly the $`l`$th coordinate for $`1\le l<K`$ is

~~~math
 \sqrt{\frac{w_l(K)}{dl}}\sum_{z\in D}\overline{x_z}^{\,ml},
 \qquad x_z=\frac{z}{\max(1,|z|)^2},\qquad
 w_l(K)=l\int_0^1\frac{r^{l-1}-r^{2K-l-1}}{(1+r^K)^2}\,dr .
~~~

Take the real part of the Hermitian pairing. Distinct $(D,m)$ give disjoint root lists by absolute heights and the assumption on torsion quotients. Within each list the roots are distinct. For $`R_{D,m;B,l}`$ take the absolute resultant of the two polynomials when the lists differ and the absolute discriminant otherwise. The pairing estimate gives

~~~math
 \langle v_{D,m},v_{B,l}\rangle
 \le \frac{b(mh_D+lh_B)-\ln R_{D,m;B,l}}d
       +\frac{b^2\ln2}{dK}+\mathbf1_{(D,m)=(B,l)}\frac{1+\ln K}{t}.
                                                                         \tag{4}
~~~

Indeed each diagonal root costs at most $1+\ln K$ before division by $d$.

For fixed powers and an orbit of ordered block pairs, the product of the corresponding resultants, or discriminants, before absolute values is a nonzero rational integer by Galois invariance. The sum of their logs is therefore nonnegative. For the pairing of $(D,p)$ with $(B,1)$ the sum over $(B,D)\in O$ is at least

~~~math
                        b t f_{p,O}\ln p.                              \tag{5}
~~~

In fact if $ID=D$, the coefficients of $`Q_{D,1}`$ lie locally in the inertia fixed field, an unramified extension of $`\mathbb Q_p`$. The symmetric functions in the $`p`$th powers are congruent modulo $p$ to the $`p`$th powers of the symmetric functions by the integral symmetric polynomial identities. Frobenius on those coefficients then gives $`Q_{D,p}\equiv Q_{\sigma D,1}\pmod p`$ locally. Their resultant has valuation at least $b$ with $`v_p(p)=1`$, by evaluation at the $b$ roots of the latter polynomial. All other factors are integral at this place. This proves (5) even at primes ramified in the normal closure.

## Optimizing the prime weights

Form the nonnegative invariant matrices
$`A_p(B,D)=f_{p,O}/a_O`$ for $(B,D)\in O$. All row and column sums are $`\sum_O f_{p,O}\le1`$, and $`\sum_{B,D} A_p(B,D)^2=t\eta_p`$. For $X\ge J$ and arbitrary nonnegative weights $`u_p`$ on primes $J\le p\le X$, expand

~~~math
                 \sum_B\left\|v_{B,1}+
                  \sum_p u_p\sum_D A_p(B,D)v_{D,p}\right\|^2 .
~~~

Every coefficient of a pairing is invariant on ordered pairs of blocks, including the entries of $`A_p^{\mathsf T} A_{p'}`$. We may therefore discard the nonnegative log products except for (5), which contributes a saving of $`2\sum_p u_p\eta_p\ln p`$ by $bt=d$. The diagonal cost from (4) is at most $`(1+\ln K)(1+\sum_p u_p^2\eta_p)`$. The total mass in each row is at most $`1+\sum_p u_p`$ and the sum of all weighted log measures over the rows is at most $`H(1+\sum_p p u_p)`$ by the column bounds. Consequently with $R=1+\ln K$ and $\lambda=(2HX+d\ln2/K)/t$,

~~~math
 0\le R\left(1+\sum_p u_p^2\eta_p\right)
      +\lambda\left(1+\sum_p u_p\right)^2
      -2L\sum_p u_p\eta_p .                                           \tag{6}
~~~

Set $`X=c\theta^2 t X_0`$ and omit the primes below $J$, whose contribution to (3) is at most $J$. If $`X<J`$ we are done. Otherwise $\theta^2 t\ge L/(cJ)$, and (1) gives $\lambda R\le\theta^2 L^2/100$ for sufficiently small $c$ depending only on $C$.

For $z\ge0$ minimize

~~~math
        g(z)=z^2/\lambda-2z+
             \frac1R\sum_{\eta_p>0}\frac{(L\eta_p-z)_+^2}{\eta_p}.
~~~

The derivative is negative at zero. At a minimum use $`u_p=(L\eta_p-z)_+/(R\eta_p)`$ for $`\eta_p>0`$, zero otherwise. Then $`z=\lambda(1+\sum_p u_p)`$, so the right side of (6) is exactly $R-g(z)$. It follows that $z\le\lambda+\sqrt{\lambda^2+\lambda R}\le \theta L/2$. Every term with $`\eta_p\ge\theta`$ contributes at least $`L^2\eta_p/(4R)`$ to the sum including its prefactor. Since $z^2/\lambda-2z\ge-\lambda$, this proves (3).

## All powers of Frobenius in one count

More generally let $`\eta_{p,k}`$ use $\sigma^k$ in the definition above, for $k\ge1$. Then

~~~math
  \sum_{\substack{p\ge J,\ k\ge1,\ p^k\le c\theta^2 t X_0
                  \\ \eta_{p,k}\ge\theta}}
                  \eta_{p,k}(\ln p)^2\ll_C J^2 .                    \tag{7}
~~~

Indeed use all these distinct exponents $p^k$ in place of the primes in (4)–(6). The congruence in (5) uses the $`k`$th iterate of Frobenius, still modulo $p$. Keep $\ln p$ in the linear term in (6) instead of replacing it by $L$. In the minimization replace $`L\eta_p`$ by $`\eta_{p,k}\ln p`$ separately at each index. The bound $z\le\theta L/2$ still works for all indices, proving (7).

For example, fix an integer $r\ge1$ and a constant $`0<\delta\le1`$. If at least $\delta t$ embeddings come from unramified primes of residue degree at most $r$, some degree $k\le r$ contributes at least $\delta t/r$ embeddings. On them $\sigma^k$ fixes the block, so $`\eta_{p,k}\ge(\delta/r)^2`$. Thus up to $`(c(\delta/r)^4 t X_0)^{1/r}`$ there are only $`O_{C,r,\delta}(J^2/L^2)`$ such primes. They have vanishing relative density in this range if $`t/X_0^{r-1}\to\infty`$.

## Simultaneous restriction at frequent degree drops

For the [record degrees produced by a positive Abel limsup](an-abel-average-of-the-least-likely-binary-pattern.md#many-strict-records-or-a-vanishing-average) under failure of uniform growth, put $`J_*`$ for the common index cutoff there. Each selected $J=\ln d$ is comparable to $`J_*`$ and (1) holds with a common constant. Suppose on a sublist of $`\gg J_*`$ records we choose intermediate fields with degrees $`t\ge T_*`$ where $`T_*\to\infty`$. Use the same prime interval for all records,

~~~math
       [Y/2,Y],\qquad Y=T_*^{1/2}J_*^2/\ln J_*.
~~~

By (3) with $`\theta=T_*^{-1/5}`$, the number of primes in this interval with $`\eta_p\ge\theta`$ for any given record is $`O(T_*^{1/5} J_*^2/(\ln J_*)^2)`$. By the prime number theorem this is an $o(1)$ fraction uniformly, since $`T_*^{-3/10}(1+\ln T_*/\ln J_*)\to0`$. Double counting shows that at all but a vanishing fraction of these primes, all but a vanishing fraction of the sublist have $`\eta_p<T_*^{-1/5}`$. In particular the fraction of unramified degree-one primes among the $t$ embeddings is then less than $`T_*^{-1/10}`$.

The estimate does not exclude primitive actions or actions with diffuse Frobenius transitions. It gives no unconditional sparsity theorem for degree records.
