# A logarithmic digit alphabet for the exact finite support bound

Let $z_1,\ldots,z_N$ be any list in an abelian group, $N\ge1$. Put

~~~math
        A=\left\{\sum_{i=1}^N b_i z_i:b_i\in\{0,1\}\right\},
          \qquad \Lambda=\left\{a\in\mathbb Z^N:\sum_i a_i z_i=0\right\}.
~~~

Write $(q-1)A$ for the sum of $q-1$ copies of $A$, equivalently the support with digits $0,\ldots,q-1$. For $t\ge1$ define

~~~math
       B_{\ln t}=\min_{M\subseteq\Lambda}
                   ((N-\mathop{\mathrm{rank}}M)\ln t+\ln\det M),
~~~

using Euclidean covolumes in the real spans and $\det 0=1$.

**Theorem.** For every integer $q\ge128 t\ln(8N)$,

~~~math
                 \boxed{\ln |(q-1)A|\ \ge\ B_{\ln t}.}                 \tag{1}
~~~

In particular if every rank-$`j`$ relation lattice has covolume at least $t^j$, then $|(q-1)A|\ge t^N$. This reduces the [alphabet of order $`tN^{3/2}`$ in (3a)](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#an-exact-lower-bound-for-a-finite-sumset) to order $t\ln(2N)$, still with no error term in the exponent. The argument uses two different scales in complementary spaces. In one we need to hit every translate, while in the other a volume estimate suffices.

## Consequences at a prime

Let $p$ be odd, $n=\lceil\log_2p\rceil$ and let $x$ have order $r\ge n$. Denote by $H_j$ the least log measure of a nontorsion algebraic unit of degree at most $j$, with value infinity for an empty class. Put

~~~math
      h_n=\min\left\{\tfrac13\ln2,\max(H_{n-1},(\ln p)/r)\right\}.
~~~

For **any** $m\ge1$ of the first $n$ sites use their powers as the list defining $A$. By the [determinant estimate (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition), every relation lattice on the selected sites has covolume at least $\exp(jh_n)$ at rank $j$, by zero padding. Thus

~~~math
          \ln |(q-1)A|\ge m h_n
                           \qquad(q\ge 256\ln(8m)).                    \tag{2}
~~~

For consecutive sites use $H_{m-1}$ in place of $H_{n-1}$ when $m\ge2$. Indeed the proof of the same estimate applies at width $m\le n$ since its size condition $e^{(2m-2)(\ln2)/3}<p$ holds, and the factor produced there has degree below $m$. The order term still holds by the complete cycle bound. In particular the full constant of the degree estimate survives at the [square root alphabet](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#the-finite-comparison) once $m$ is sufficiently large.

There is also an exact statement for an arbitrary selection of $m$ elements from a multiplicative coset of order $r\ge 2$. For any positive integer $b$, take the canonical lifts of these elements to the Teichmüller group modulo $p^b$. The [full cycle formula (5)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field) gives

~~~math
      \ln |(q-1)A|\ge m\min\left\{\tfrac13\ln2,\frac{b\ln p}r\right\}
                           \qquad(q\ge 256\ln(8m)).                    \tag{3}
~~~

A common multiplicative factor is invertible and can be dropped. For $r\ge3b\log_2p$ this gives $(p^b)^{m/r}$ distinct sums or more. At $m=r$ they cover all residues modulo $p^b$.

## The volume bound

We prove (1) even for a real lattice $\Lambda$ of arbitrary rank in $\mathbb R^N$, replacing the cardinality by the volume of the image of $[0,q)^N$ in $\mathbb R^N/\Lambda$. Use the quotient measure induced by Euclidean volume on a fundamental domain. For integer $\Lambda$ this image has volume exactly $|(q-1)A|$, since two half-open unit cubes with integer corners have disjoint images or identical images according to the class of their corners, and each has projected volume one.

Use the Gaussian mass

~~~math
        \rho_a(L+y)=\sum_{w\in L+y}\exp(-\pi\|w\|_2^2/a^2).
~~~

The [stable Gaussian estimate (9)](../2026-12-18/a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md#a-gaussian-estimate-using-the-intermediate-codimension) gives

~~~math
          \rho_a(L+y)\le\rho_a(L)
                  \le(1-e^{-1/(2\mathrm e a^2)})^{-\mathop{\mathrm{rank}}L}
                                                                        \tag{4}
~~~

if every sublattice of $L$ has determinant at least one. The first inequality holds for every lattice by Poisson summation, including a shift out of its span by orthogonality.

Set $u=8t$. Choose a lattice $M$ attaining $B_{\ln u}$, with codimension $k$, and write $`V=\mathop{\mathrm{span}}M`$, $W=V^\perp$ and $`J=\mathop{\mathrm{proj}}_W\Lambda`$. The minimum exists by discreteness in each exterior power. Saturation shows $M=\Lambda\cap V$, so $J$ is a lattice. Every sublattice of either

~~~math
                        u M^\vee,\qquad J/u
~~~

has determinant at least one. Here the dual $M^\vee$ is taken in $V$. Indeed comparison to the kernel of an orthogonal quotient of $M$ of rank $j$ bounds that quotient's determinant by $u^j$. Dualizing gives the first assertion, since it suffices to test primitive sublattices. For the second, lift a basis of any rank-$`j`$ sublattice of $J$ to $\Lambda$ and adjoin it to $M$. Minimality bounds the projected determinant below by $u^j$.

### Hitting every class in the first space

Put

~~~math
          L=\ln(8N),\qquad R=4u\sqrt L,\qquad a=R\sqrt L=4uL .
~~~

For every $y\in V$ the translate $M+y$ contains a vector of ambient sup norm less than $a$. Indeed (4) gives

~~~math
          \rho_{1/R}(M^\vee)
                \le (1-e^{-8L/\mathrm e})^{-N}\le 4/3 .
~~~

For the last inequality use $8/\mathrm e>2$ and $(1-(8N)^{-2})^N\ge 1-N(8N)^{-2}$. By Poisson summation on $V$, the zero frequency contributes $R^{N-k}/\det M$ and the absolute sum of the other contributions is at most a third of this. Consequently $\rho_R(M+y)\ge\rho_R(M)/2$.

Sample $X$ on $M+y$ with probability proportional to $`\exp(-\pi\|X\|_2^2/R^2)`$. For each standard coordinate and each real $\lambda$, completing the square and using the centered translate inequality gives

~~~math
        \mathbb E e^{\lambda X_i}
             \le 2 e^{\lambda^2 R^2/(4\pi)} .
~~~

The two tails give $\Pr(|X_i|\ge a)\le4e^{-\pi a^2/R^2}$. Summing over the $N$ coordinates gives a number below one, as claimed.

### Measuring the classes in the complementary space

Write $`U=\{w\in W:\|w\|_\infty<a\}`$. Its image in $W/J$ has volume at least $t^k$. For $k=0$ the statement is immediate. For $k>0$ sample a continuous Gaussian on $W$ with density $`s^{-k}\exp(-\pi\|w\|_2^2/s^2)`$ at $s=u/2$. Each coordinate has variance at most $s^2/(2\pi)$, so $U$ has probability at least $1-2Ne^{-\pi a^2/s^2}\ge 1/2$. Modulo $J$, the density at any class represented by $w$ is at most

~~~math
        s^{-k}\rho_s(J+w)
          \le (2/u)^k(1-e^{-2/\mathrm e})^{-k}\le(4/u)^k
~~~

by (4) for $J/u$, using $`\mathop{\mathrm{rank}} J\le k`$. Hence the projected volume is at least $\frac12(u/4)^k\ge t^k$.

### Combining the two estimates

Above each class represented by $w\in U$ the image in $\mathbb R^N/\Lambda$ of the open cube $(-2a,2a)^N$ contains the full fiber of volume $\det M$. Indeed each point of this fiber has a representative $w+y$ for some $y\in V$, and we can choose $y$ of sup norm below $a$ by adding an element of $M$. Quotient measure disintegrates as the ordinary measures on $W/J$ and $V/M$. To see this take the orthogonal sum of their fundamental domains, first reducing the $W$ coordinate by a lift from $J$ and then the $V$ coordinate by $M$.

The image of the cube therefore has volume at least $t^k\det M\ge\exp(B_{\ln t})$. Its side length is $4a=128t\ln(8N)$, so translation into the stated box proves (1).

## One logarithmic alphabet for every stride

Let $`H_*`$ denote the infimum of log measure over nontorsion algebraic units. In the [exact stride profile (2)](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md) the alphabet can now be reduced to the same logarithmic size for **all** strides. For $n=\lceil\log_2p\rceil$ put $Q=\lceil256\ln(8n)\rceil$ and

~~~math
        K_j=\#\left\{\sum_{i=0}^{n-1} a_i x^{ji}\bmod p:
                                      0\le a_i\lt Q,\quad a_i\in\mathbb Z\right\}.
~~~

Use all odd primes and all $x$ of order at least $n$. For every integer $j\ge1$,

~~~math
      \sup_{p,x}\frac{\ln K_j}{\ln K_1}
            =\lim_{n\to\infty}\max_{p,x:\,\lceil\log_2p\rceil=n}
                        \frac{\ln K_j}{\ln K_1}
            =\min\{j,(\ln2)/H_*\},                                     \tag{5}
~~~

with the quotient infinite at $`H_*=0`$. In particular for a specified integer $j\ge2$, the assertion $K_j\le K_1^{j-1}$ at every eligible pair is equivalent to $`H_*\ge(\ln2)/(j-1)`$. The existence of even one such $j$ remains open.

Indeed $K_j\le K_1^j$ by cutting a longer word into blocks, and $K_j\le p$. The [all-prime determinant threshold](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#a-sharp-threshold-for-the-first-reading-alone) and (1) with $`t=e^{H_*}`$ give $`\ln K_1\ge nH_*`$, since $`H_*`$ is below $(\ln2)/3$ by the degree-ten example. This proves the upper bounds.

For sharpness use the [fixed-unit construction](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) with log measure $0<H<(\ln2)/3$ approaching $`H_*`$. It gives a fixed unit $\alpha$ of degree $d$ with $\ln M(\alpha^j)=jH$ for every positive $j$, and eligible reducing pairs at every sufficiently large bit length. There $\ln K_j/n\le\min(jH,\ln2)+o(1)$ by the embedding count, since $Q\le n^2$ eventually. At any fixed $j$ the prefix of length

~~~math
               w=\min\left(n,\left\lfloor
                 \frac{\ln p-(3d+1)\ln n}{jH}\right\rfloor\right)
~~~

has $w/n\to\min(1,(\ln2)/(jH))$ and preserves every equality at reduction by the norm estimate at the same link. At $\alpha^j$ every sublattice of the relation lattice in this prefix has determinant at least $e^{jH}$ to its rank by Jensen on successive orthogonalized rows. Apply the estimate (6) below at the fixed $t=e^{jH}$ and alphabet $Q\to\infty$ to obtain $\ln K_j\ge wjH-o(n)$. Thus $\ln K_j/n\to\min(jH,\ln2)$. Divide by the corresponding rate at $j=1$ and let $H$ decrease to $`H_*`$ to prove (5).

## The error for smaller alphabets

For absolute positive constants $c,C$, every list in the introduction also satisfies

~~~math
      \boxed{\ln |(q-1)A|\ \ge\ B_{\ln t}-CN e^{-cq/t}}
                              \qquad(t\ge1,\ q\ge Ct).                \tag{6}
~~~

In particular if every rank-$`j`$ relation lattice has covolume at least $t^j$ with fixed $t$, the support has log size at least $N(\ln t-o(1))$ for any alphabet tending to infinity.

Take $u=8t$ and use the minimizing split $M,J$ at $\ln u$ as before. Put $s=\sqrt{qu}$ and let $X$ have independent integer coordinates with weights proportional to $\exp(-\pi a^2/s^2)$. By the translated Gaussian estimate each output probability is at most

~~~math
          \frac{\rho_s(\Lambda)}{\rho_s(\mathbb Z^N)}
              \le s^{-N}\rho_s(M)\rho_s(J).
~~~

Here the numerator bound follows by summing over the projection to $J$ and using the centered translate inequality on $M$. The denominator is at least $s^N$ by Poisson summation. On the first space Poisson summation and (4) give

~~~math
          s^{-(N-k)}\rho_s(M)=\frac{\rho_{1/s}(M^\vee)}{\det M}
                              \le\frac{\exp(CNe^{-cq/t})}{\det M}.
~~~

On the other space the function $a^{-k}\rho_a(J)$ is nonincreasing by Poisson summation on the span of $J$, since its dimension is at most $k$. Thus at $s\ge u/2$,

~~~math
              s^{-k}\rho_s(J)\le(2/u)^k\rho_{u/2}(J)
                                  \le(4/u)^k\le t^{-k}.
~~~

Together these bounds give peak at most $\exp(-B_{\ln t}+CNe^{-cq/t})$. By the same square completion as before, the probability of $|X_i|\ge q/2$ is at most $2\exp(-\pi q^2/(4s^2))$. By independence a box of $q$ consecutive integers per site has probability at least $\exp(-CNe^{-cq/t})$ when $q\ge Ct$. Its output set is a translate of $(q-1)A$. Dividing this probability by the peak bound proves (6).
