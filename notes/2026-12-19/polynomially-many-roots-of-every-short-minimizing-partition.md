# Polynomially many roots of every short minimizing partition

A small minimum at a short word length forces a large family of multipliers at a longer length. The short word is still **exactly minimizing**. At the longest root degree the log count is exactly the short minimum times that degree. This gives a test on the number of multipliers in a single prime field, with the cutoff specified by the minimum in that field alone.

For instance take $m=2^i$ and $n=m^2$. If uniform growth fails, then on a set of indices $i$ of lower logarithmic density at least $1/4$, at least $2^{n-n^{0.84}}$ primes of $n$ bits each have **more than $\sqrt n$ distinct multipliers** within a factor of $16$ of that prime's minimum in log count. This remains true with digits through $n$ at the counted multipliers and just binary digits at the minimum. The minimum rate at every one of these primes tends to zero.

The [earlier array](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md) allowed root degrees through $n^{o(1)}$ with a ratio tending to one. Here the root degrees run through an arbitrary fixed power of $n$ below one. We prove a tradeoff between the exponent, the relative tolerance and the frequency of the examples.

## The quantities at one prime

Use natural logarithms and write

~~~math
   S_v^{(M)}(z)=\ln\#\left\{\sum_{a=0}^{v-1} c_a z^a:
                                   c_a\in\{0,\ldots,M\}\right\},
   \qquad S_v=S_v^{(1)} .
~~~

At an odd prime $p$ of bit length $n$ put

~~~math
   P_v(p)=\min_{\mathop{\mathrm{ord}}_p z\ge n} S_v(z),\qquad
   P_v^{\ast}=\min_{p\text{ of }v\text{ bits}} P_v(p).
~~~

In $P_v^{\ast}$ the order requirement is $v$. A binary partition specifies which pairs of labeled binary words have equal sums. A partition minimizing at width $v$ means one attaining $P_v^{\ast}$.

Fix any real $h>1$. For each $i$ set

~~~math
     j=\lceil hi\rceil,\qquad m=2^i,\qquad n=2^j,\qquad
     R=n/m,\qquad \eta=0.32(1-1/h).
~~~

**Theorem 1.** Suppose $P_v^{\ast}/v$ has lower limit zero. Outside a set of indices $i$ with finite sum of $1/i$, the following holds for all sufficiently large $i$. For **each** minimizing partition at width $m$ there are at least

~~~math
                             2^{n-n^{1-\eta}}                          \tag{1}
~~~

distinct primes $p$ of $n$ bits at which this partition is realized by a multiplier $y$ satisfying

~~~math
     S_m(y)=P_m(p)=P_m^{\ast},\qquad
     \mathop{\mathrm{ord}}_p y>p^{1/3},\qquad
                  \gcd(\mathop{\mathrm{ord}}_p y,R!)=1 .
~~~

At each of them let $`\mathcal X=\{x\in\mathbb F_p^\times:x^r=y\text{ for some }1\le r\le R\}`$. There is a root of every degree through $R$ in $\langle y\rangle$. Counting all the roots in the field, for an absolute $c>0$,

~~~math
  \boxed{\begin{aligned}
        |\mathcal X|&\ge R\exp\left(c\,\frac{\ln R}{\ln\ln R}\right),
     \\ S_n(x)&\le S_n^{(n)}(x)=(1+o(1)) R P_m^{\ast}
                                &&(x\in\mathcal X),
     \\ S_n(x)&=(1+o(1))R P_m^{\ast} &&(x\in\mathcal X),
     \\ S_n(x)&=R P_m^{\ast} &&(x^R=y).
  \end{aligned}}                                                     \tag{2}
~~~

In fact whenever $x^r=y$, every equality of sums with digits through $n$ on the first $n$ powers of $x$ splits separately on the residue classes modulo $r$.

There is also an exact minimum formula. Among all pairs $p,x$ at bit length $n$ with $x^R$ of order greater than $p^{1/3}$ coprime to $R!$, require that every equality between binary words of length $n$ at $x$ split by classes modulo $R$. Then

~~~math
                 \boxed{\displaystyle\min_{p,x} S_n(x)=R P_m^{\ast}.}     \tag{3}
~~~

**Theorem 2.** Under the same hypothesis, fix $C>h^3$. There is a set of indices $i$ of lower logarithmic density at least

~~~math
                         1-\frac{3\ln h}{\ln C}                        \tag{4}
~~~

on which the primes in Theorem 1 satisfy, uniformly for every $x\in\mathcal X$,

~~~math
        S_n^{(n)}(x)\le C P_n^{\ast}\le C P_n(p),\qquad P_n(p)/n=o(1).     \tag{5}
~~~

Lower logarithmic density is the lower limit of the sum of $1/i$ over the set through $I$, divided by $\ln I$.

## A sufficient counting test

For example, it suffices for uniform exponential growth to find $s_0>0$ such that eventually at $n=4^i$, outside at most $2^{n-n^{0.84}}/2$ primes of $n$ bits, every prime with $P_n(p)\le s_0 n$ satisfies

~~~math
    \boxed{\displaystyle
      \#\{x:\mathop{\mathrm{ord}}_p x>p^{1/3},
                      \ S_n^{(n)}(x)\le 16P_n(p)\}\le\sqrt n .}         \tag{6}
~~~

Indeed $h=2$ gives $\eta=0.16$ and every root has order at least the order of $y$. It even suffices to bound only the roots of each single $y$ realizing $P_{\sqrt n}(p)$ with the displayed order and coprimality conditions of Theorem 1. One may enlarge the allowance $\sqrt n$ by any fixed power of $\ln n$. Other choices of $h$ allow the tolerance in (6) to be arbitrarily close to one, with a smaller power of $n$ in the allowance.

## The exact short minimum and its field

Let $s_i$ be the minimum of $S_{2^i}(\beta)/2^i$ over nontorsion algebraic units $\beta$. The [ordinary minimum comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives $s_i\downarrow0$ under the hypothesis and $s_i\gg i^{-3}$. By [the original width theorem (1)](the-original-prime-width-at-almost-every-dyadic-scale.md), outside a set of $i$ of finite harmonic sum,

~~~math
            P_m^{\ast}=m s_i,\qquad P_m(p)\ge m s_i
                  \quad\text{at every prime of bit length }n .
~~~

Also each minimizing partition at $m$ occurs at some native minimizing unit $\beta$. Uniformly over all these units, after discarding another set of finite harmonic sum, writing $E=\mathbb Q(\beta)$, $d=[E:\mathbb Q]$ and $H=\ln M(\beta)$ for its log Mahler measure, we have

~~~math
          d\ln n=o(m s_i),\qquad (1-o(1))s_i\le H\le s_i .           \tag{7}
~~~

Indeed set $V_i=\ln(1/s_i)$ and $\Delta_i=s_i-s_{i+1}$. The [two-block and shorter width estimates (4) and (8)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) at $m$ give $d\ll m\Delta_i s_i^{1/3}/V_i$ since $2S_m(\beta)-S_{2m}(\beta)\le 2m\Delta_i$. Now

~~~math
       \sum_i\frac1i\frac{i\Delta_i}{s_i^{2/3}V_i}<\infty
~~~

by $\Delta_i/s_i^{2/3}\le3(s_i^{1/3}-s_{i+1}^{1/3})$. Outside a set of finite harmonic sum the second factor tends to zero. To see this discard, for each integer $k\ge1$, the indices beyond a sufficiently large cutoff where the factor exceeds $1/k$, making their sum of reciprocals at most $2^{-k}$. This proves the degree bound since $\ln n\ll_h i$. The rest follows from the [binary and embedding bounds (5)](a-local-descent-and-a-summable-bound-for-all-marked-classes.md#a-common-unit-and-its-powers).

For every nontorsion unit $u\in E$, minimality and the same embedding boxes give

~~~math
           m s_i\le S_m(u)\le m\ln M(u)+d\ln(4m).
~~~

Thus every such unit has log measure strictly greater than $H/2$. This implies that $X^a-\beta$ is irreducible over $E$ for every integer $a\ge1$. A factorization would give a factor of degree $1\le b\le a/2$ whose root product $u\in E$ has $u^a=\beta^b$, hence log measure at most $(b/a)H$. The product and its inverse are integral.

## Restricting the cyclotomic part of all radical fields

Write $\mathcal C$ for the union of the cyclotomic fields, $w=|\mu(E)|$ for the number of roots of unity in $E$, and $F_a=E(\beta^{1/a})$ with any choice of root. The [cyclotomic intersection argument](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#controlling-the-cyclotomic-intersection-of-every-radical-field) gives

~~~math
              F_a\cap\mathcal C\subset B_0=F_w\cap\mathcal C,\qquad
                   [B_0:\mathbb Q]\le i^{O(1)}.                      \tag{8}
~~~

We detail why the weaker minimality comparison with $H/2$ here suffices. Put $U=E\mathcal C$ and $\xi^a=\beta$. The Galois extension $U(\xi)/U$ acts on $\xi$ by a subgroup of the $`a`$th roots of unity, of order $a/b$ say. Then $\gamma=\xi^{a/b}\in U$, $\gamma^b=\beta$ and $[E(\gamma):E]=b$. Comparing degrees gives $F_a\cap U=E(\gamma)$. Indeed $[U(\xi):U]\le[F_a:F_a\cap U]\le a/b$.

The extension $E(\gamma)/E$ is abelian. For $b>1$ it contains a primitive $`b`$th root of unity $\zeta$ and an automorphism $\tau$ with $\tau\gamma=\zeta\gamma$ by irreducibility and normality. Write $\sigma\gamma=\zeta^{c_\sigma}\gamma$, $\sigma\zeta=\zeta^{\chi_\sigma}$. Commutativity implies

~~~math
              (\chi_\tau-1)c_\sigma=\chi_\sigma-1\pmod b .
~~~

Take a representative $l$ of $\chi_\tau-1$ with $|l|\le b/2$. If it is nonzero, $\gamma^l/\zeta\in E$ is a nontorsion unit of log measure at most $|l|H/b$, impossible. Therefore every $\chi_\sigma=1\bmod b$, so $b\mid w$. All $`b`$th roots of $\beta$ belong to $F_w$. This proves the inclusion, also immediate for $b=1$.

The [abelian subfield bound (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives $[E\cap\mathcal C:\mathbb Q]\ll(\ln(2d))^3\ll i^3$. In particular $\varphi(w)\ll i^3$ and $w\ll i^6$ by $\varphi(w)^2\ge w/2$. Finally $[B_0:E\cap\mathcal C]=[EB_0:E]\le w$ by the compositum formula for the abelian field $B_0$.

## How to obtain more roots than degrees

Let $g$ be the product of the first

~~~math
                     k=\left\lfloor\frac{\ln R}{400\ln\ln R}\right\rfloor
~~~

primes. By the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) these primes are below $(\ln R)^2$ for large $R$, so $g\le R^{1/200}$. Put $R_0=R^{2/3}$. We first arrange the factors of $p-1$ through $R_0$, requiring $g\mid p-1$. We will handle the primes between $R_0$ and $R$ separately.

There exists $`u\in\mathop{\mathrm{Gal}}(\mathcal C/B_0)`$, viewed in $`\widehat{\mathbb Z}^{\,\times}`$, satisfying

~~~math
              u\equiv1\bmod g,\qquad
              a=\prod_{\ell\le R_0}\ell^{v_\ell(u-1)}
                          \le g\, i^{O(1)}.                           \tag{9}
~~~

Products indexed by $\ell$ here and below run over primes. To see this let $`G_0=\mathop{\mathrm{Gal}}(\mathcal C/\mathbb Q(\mu_g))`$ and $`G=\mathop{\mathrm{Gal}}(\mathcal C/B_0(\mu_g))`$. Then $G_0$ is a product of local groups, the full groups of $\ell$-adic units except for the restriction to $1\bmod\ell$ at $\ell\mid g$. We have $[G_0:G]\le i^{C_0}$ by (8), for an absolute $C_0$. Write $b_\ell$ for the index of the image of $G$ in each local group. Then $\prod_\ell b_\ell\le i^{C_0}$ by projection onto finite subproducts.

Take $Z=i^{C_0+5}$, which contains all the prime factors of $g$ for large $i$. Choose $u$ by Haar probability on $G$ and put $e_\ell=\mathbf 1_{\ell\mid g}$. For $t\ge1$ the probability $v_\ell(u-1)\ge e_\ell+t$ is at most

~~~math
                \min\{1,\ b_\ell/((\ell-1)\ell^{t-1})\}.
~~~

This follows by comparing indices in the local group, including at $\ell\mid g$ where the ambient index is $\ell^t$. For $b_\ell=1$ the sum over $t$ is $O(1/\ell)$. Otherwise this sum times $\ln\ell$ is $O(\ln b_\ell)$, by summing up to $\lceil\log_\ell(2b_\ell)\rceil$ and a geometric tail for $\ell\le 2b_\ell$, and using $O(b_\ell\ln\ell/\ell)$ for larger $\ell$. Hence

~~~math
       \mathbb E\sum_{\ell\le Z}(v_\ell(u-1)-e_\ell)\ln\ell
                       \ll\ln Z+\ln[G_0:G]\ll\ln i .
~~~

Here $\sum_{\ell\le Z}(\ln\ell)/\ell\ll\ln Z$ by the elementary prime bounds. Fix one choice with at most this cost. For each $Z<\ell\le R_0$ the subgroup of $G$ supported on that coordinate has index at most $i^{C_0}$ in the full local group. Indeed it is the kernel of the local map to $G_0/G$. Since $\ell-1>i^{C_0}$ one can multiply $u$ by an element supported there to have $u\not\equiv1\bmod\ell$. These changes preserve the chosen small coordinates. This proves (9).

Set $F=F_a$ and

~~~math
               B=a\prod_{\ell\le R_0}\ell,\qquad V=F(\mu_B).
~~~

By (8) the element $u$ fixes $F\cap\mathcal C$ and induces an element $`z\in\mathop{\mathrm{Gal}}(V/F)`$. At a degree-one prime of $F$ of rational norm $p$ with this Frobenius, $p\equiv u\bmod B$. Consequently the part of $p-1$ supported on primes at most $R_0$ equals $a$ exactly. The reduction $y$ of $\beta$ is an $`a`$th power, so its order divides $(p-1)/a$.

## Conditional prime counts up to the full root range

We prove that a positive fraction of the prime ideals just specified, counted in the dyad up to $X=2^n$, have $p-1$ divisible by no prime in $(R_0,R]$. This step lets $R$ grow polynomially even with an extra factor $g$ in the base degree.

For either $D=B$ or $D=B\ell$ with $R_0<\ell\le R$, use the abelian extension $F(\mu_D)/F$ and write $f=[F:\mathbb Q]=ad$. Let $\mathfrak D_F$ be the absolute field discriminant and $\mathcal Q_D$ the maximum norm of the finite conductors of the associated Hecke characters. The [power basis and conductor estimates](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) give
$\ln\mathfrak D_F\le f\ln f+2fH$ and $\mathcal Q_D\le D^f$. Indeed $\beta^{1/a}$ has degree $f$ and log measure $H$, and the cyclotomic action away from $D$ factors through the ideal norm modulo $D$. Therefore

~~~math
  \begin{aligned}
     \ln(\mathfrak D_F\mathcal Q_D f^f)
          &\ll f(\ln(2f)+\ln D)
          \\ &\ll_h m R^{1/200+2/3} i^{O(1)}
                =o(n^{1-\eta}).
  \end{aligned}                                                      \tag{10}
~~~

The last step uses $1/200+2/3<1-0.32$ and $R=n^{1-1/h+o(1)}$.

By [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3), the count of prime ideals of $F$ in this dyad with any specified Frobenius $v$ in $`G_D=\mathop{\mathrm{Gal}}(F(\mu_D)/F)`$ is

~~~math
         \frac{1+o(1)}{|G_D|}
                       \big(J-\chi(v)J_\sigma\big),\qquad
            J_t=\int_{X/2}^X\frac{z^{t-1}}{\ln z}\,dz,\quad J=J_1 .   \tag{11}
~~~

The correction is absent or comes from a single real character and zero for this extension. All errors are uniform in $D,v$. In fact (10) makes both relative errors of that theorem tend uniformly to zero at $X$ and $X/2$. For the subtractive case the main term at $X$ is $O((1-X^{\sigma-1})X/\ln X)$ by integrating from $X^\sigma$ to $X$, while $J-J_\sigma\gg(1-X^{\sigma-1})X/\ln X$ since $z\ge\sqrt X$ on the dyad. Thus the errors stay relative on taking differences. Also [their Theorem 3.3](https://arxiv.org/pdf/1803.02823#page=12) gives $1-\sigma\ge\exp(-o(n^{1-\eta}))$ by (10). As $|G_D|\le D$, even a single class supplies at least $2^{n-o(n^{1-\eta})}$ prime ideals.

For each $R_0<\ell\le R$ put

~~~math
       b'_\ell=\frac{\ell-1}{[F(\mu_{B\ell}):V]} .
~~~

These are integers with $`\prod b'_\ell\le i^{O(1)}`$. In fact the image of $`\mathop{\mathrm{Gal}}(\mathcal C/(F\cap\mathcal C))`$ in the full cyclotomic group has index at most $[B_0:\mathbb Q]$. Intersecting with the subgroup fixing $\mu_B$ can only reduce the index within that subgroup. Its projection to the factors at the new primes has index at least the product of the separate indices $b'_\ell$, proving the claim.

Among prime ideals with Frobenius $z$ in $V/F$, the condition that their norm be $1\bmod\ell$ selects at most one lift of $z$ to $G_{B\ell}$. To estimate this conditional proportion use (11) **within that one extension**, summing over the entire coset of lifts for the denominator. If the exceptional character is constant on the coset, all its main terms coincide. Otherwise the two signs occur equally often, and no individual main term exceeds twice their average. All prime ideals under consideration are coprime to $B\ell$ for large $i$, apart from possible higher residue degree ideals above its prime factors. Those ideals can be discarded, since the total number of higher residue degree ideals is $O(f\sqrt X)$, negligible here even after summing over $\ell$. Hence the conditional proportion is at most

~~~math
                           (2+o(1))\,b'_\ell/(\ell-1).
~~~

The indices larger than one add $o(1)$ to the sum since there are $O(\ln i)$ such indices and each is polynomial in $i$. All the bounds together sum to

~~~math
                 2\ln(3/2)+o(1)<1 .                                 \tag{12}
~~~

For clarity, $\sum_{\ell\le v}(\ln\ell)/\ell=\ln v+O(1)$ follows by expanding $\ln(\lfloor v\rfloor!)$ in prime powers. The rounding errors cost $O(v)$ by the elementary prime bounds and the terms from higher powers also cost $O(v)$. Partial summation on $(R^{2/3},R]$ gives (12). This proves the positive fraction claimed above.

Each rational prime accounts for at most $f$ ideals. We may further remove all rational primes where a reduction of $\beta$ has order at most $X^{1/3}$. They divide the product of the nonzero norms of $\beta^a-1$ for $1\le a\le X^{1/3}$, with total log magnitude $O(dX^{1/3}+H X^{2/3})$. At least $2^{n-o(n^{1-\eta})}$ primes remain, giving (1). At each prime, $p-1$ is divisible by $g$ and the order of $y$ is coprime to all integers through $R$.

## The number and the costs of the roots

At any remaining prime, for every $r\le R$ the equation $x^r=y$ has a solution in $\langle y\rangle$, hence exactly $\gcd(r,p-1)$ solutions in the field. Different indices have disjoint sets of solutions, since a common solution would have order at most $R$ and at least the order of $y$. Therefore

~~~math
 \begin{aligned}
       |\mathcal X|
         &\ge\sum_{r\le R}\gcd(r,g)
             =\sum_{b\mid g}\varphi(b)\lfloor R/b\rfloor
         \\ &\ge \tfrac12 R\prod_{\ell\mid g}(2-1/\ell)
                 \ge \tfrac12 R(3/2)^k .
 \end{aligned}
~~~

This proves the first estimate of (2).

For $x^r=y$, choose $\xi^r=\beta$. The reduction on $E$ carrying $\beta$ to $y$ extends to the order generated over its integers by $\xi$, sending $\xi$ to $x$, since $T^r-\beta$ is monic irreducible over $E$. The unit $\xi$ has degree $rd$ and log measure $H$. Every polynomial $P$ of degree below $n$ with integer coefficients of magnitude at most $n$ and $P(\xi)\ne0$ satisfies

~~~math
      \ln|N_{\mathbb Q(\xi)/\mathbb Q} P(\xi)|
                   \le nH+rd\ln(n^2)=o(n)<\ln p
~~~

by (7). Thus every equality in question lifts. It splits modulo $r$ by independence of $1,\xi,\ldots,\xi^{r-1}$ over $E$. In particular the short partition is preserved at $y$, using $r=1$ and length $m$. For all $x^r=y$ the [binary lower bound and embedding count](a-local-descent-and-a-summable-bound-for-all-marked-classes.md#a-common-unit-and-its-powers) give

~~~math
         nH\le S_n(x)\le S_n^{(n)}(x)
                \le nH+rd\ln(4n^2)=(1+o(1))R P_m^{\ast} .
~~~

The last upper bound uses the same boxes with each coordinate range enlarged by the digit bound $n$. By (7) the endpoints agree up to relative $o(1)$.

At $r=R$ the $R$ independent classes have exactly $m$ positions each and all their values can be chosen independently, so $S_n(x)=R S_m(y)=R P_m^{\ast}$. Conversely any pair in (3) gives $S_n(x)=R S_m(x^R)\ge R P_m^{\ast}$ by the short minimum comparison above. This finishes Theorem 1.

## How often the whole family is close to the longer minimum

Set $L_i=\ln(1/s_i)$. This sequence is nondecreasing and $L_i\le3\ln i+O(1)$. For a fixed starting index $i_0$ we have

~~~math
       \sum_{i=i_0}^I \frac{L_{\lceil hi\rceil}-L_i}{i}
                 \le 3(\ln h)\ln I+O_h(1).                           \tag{13}
~~~

Indeed each increase $L_{k+1}-L_k$ contributes with weight at most $\sum_{k/h<i\le k}1/i=\ln h+O_h(1/k)$. The errors sum to a bounded amount by partial summation since $L_k=O(\ln k)$.

The ratio of the maximum digit log count in (2) to $P_n^{\ast}$ is $(1+o(1))s_i/s_{\lceil hi\rceil}$, outside a set of $i$ of finite harmonic sum. Here we used the original width theorem also at the longer width, and the preimage of its exceptional set under $i\mapsto\lceil hi\rceil$ still has finite harmonic sum. For any $h^3<C'<C$, (13) bounds the upper logarithmic density of indices with $s_i/s_{\lceil hi\rceil}>C'$ by $3\ln h/\ln C'$. At the remaining indices (5) follows eventually from (2), with $P_n(p)/n\le(1+o(1))s_i$. Let $C'$ increase to $C$ to obtain (4).

This gives a conditional lower bound on the number of competitors at one prime and an exact formula for the cost of the prescribed splitting. Proving the upper bound (6), or otherwise ruling out this family when the rate tends to zero, remains open.
