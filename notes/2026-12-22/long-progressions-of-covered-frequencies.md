# Long progressions of covered frequencies

We prove a uniform bound for the [progression question (12)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#progressions-at-one-precision). At $8n$ steps we obtain the exponent $3/2$ on the density. At $n^2$ steps we obtain the target exponent two. The estimates allow an additive error smaller than every fixed power of $1/n$. Such an error is harmless in the original question.

## The uniform bound

Fix an integer $L\ge68$. At an $n$-bit prime $p$ take $m=Ln$ and $x$ of order at least $m$. Put

~~~math
 \begin{aligned}
       A&=\sum_{0\le i\lt m}\{0,x^i\},
       \\ U(Q)&=\{\xi\in\mathbb F_p^\times:
           \exists b\in A\setminus\{0\},
             \ \|\xi b x^i/p\|\le 1/(mQ)\quad (0\le i\lt m)\},
       \\ U&=U(64n),\qquad
       D_T=\{\xi\ne0:\ k\xi\in U\ \ (1\le k\le T)\},
       \\ \mu&=|U|/(p-1),\qquad \delta_T=|D_T|/(p-1).
 \end{aligned}
~~~

The norm signs denote distance to the nearest integer. The subset sum may depend on $k$. Write

~~~math
                    E_c(n)=\exp\left(-c\frac{(\ln n)^2}{\ln\ln n}\right).
~~~

**Theorem.** For every $\epsilon>0$ there is $c>0$ such that for all sufficiently large $n$, **at every eligible input**, simultaneously for $1\le s\le2$ and integers $`8n\le T<p`$ with $T\ge n^s$,

~~~math
            \boxed{\displaystyle \delta_T\le
                     n^\epsilon\mu^{1+s/2}+ E_c(n).}
~~~

If $`\mu>E_c(n)`$ the additive error can be omitted. In particular $`\delta_{n^2}\le n\mu^2+E_c(n)`$. The same bound at $8n$ in place of $n^2$ would imply uniform exponential growth of ordinary subset sums. Indeed under failure, [equation (13)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#progressions-at-one-precision) gives inputs at each sufficiently large bit length with $`\delta_{8n}\gg_L n^2\mu^2`$ and $\mu$ bounded below by a fixed inverse power of $n$.

Two features of the proof are that one can pass from many denominators to one through arbitrarily many scales, and that the cost of counting primitive fractions can be bounded by $\exp(O(d\ln(2d)))$ in variable degree $d$.

## One denominator for the entire progression

For a sufficiently small absolute $c>0$ and $`\mu>E_c(n)`$ we prove

~~~math
                \boxed{\displaystyle
                 U(64nT)\subseteq D_T\subseteq U(8nT)
                       \qquad(8n\le T\lt p).}                            \tag{1}
~~~

This also holds at all sufficiently large reductions of any fixed nontorsion algebraic unit with log measure below $(\ln2)/L$, by the [fixed-polynomial estimate (2)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#the-experiment) with $Q=64n$. The first inclusion follows at once by using the same denominator for every multiple.

Here and below $C$ in estimates denotes an absolute constant which may change. By the [degree estimate (4)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#one-aligned-frequency-gives-a-degree-bound), $x$ comes from a nontorsion unit $\beta$ of degree $d$ with minimal polynomial $P$ and log measure $H$ satisfying

~~~math
                 d\le \frac{2c\ln n}{\ln\ln n},\qquad mH<\ln p .     \tag{2}
~~~

Indeed the parameter $a$ there is $4n$. The upper bound makes $\exp(Cd\ln(2d))$ smaller than any prescribed fixed power of $n$ by choosing $c$ first in terms of $C$ and the power.

Use $O=\mathbb Z[\beta]$ and the [numerator lattice](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#the-numerator-lattice) $\Lambda$. Recall that $\lambda$ extracts the coefficient of $\beta^{d-1}$ and that $\Lambda$ consists of the vectors $w$ with

~~~math
                 \lambda(wb)\equiv \pi(w)\bar b/p\pmod1
                                     \quad (b\in O)
~~~

for some $`\pi(w)\in\mathbb F_p`$, where the bar denotes reduction. Thus $\Lambda/O$ has order $p$, multiplication by $b$ acts on that quotient by $\bar b$, and every nonzero $w\in\Lambda$ has absolute norm at least $1/p$.

Write $r=1/(64mn)$. At radius $r'\le r$, every aligned numerator $y$ has a representative $w\in\Lambda$ whose **real** values $\lambda(w\beta^i)$ are the centered phases through $i=m-1$. Indeed $`r\|P\|_1\le r2^d e^H<1`$ by (2), so the recurrence holds over the reals. For a denominator use $b$ for a binary reading in $O$, mapping to $\bar b$ in the prime field.

### A product estimate with no root separation

For any vector $w$ in the complexified embedding space let

~~~math
               \|w\|_*=\max_{0\le i\lt m}|\lambda(w\beta^i)|.
~~~

Write $`w_z`$ for the component at a conjugate $z$. We claim that

~~~math
             \prod_z |w_z|
                \le (C\sqrt d\,\|w\|_*)^d e^{-mH}.                    \tag{3}
~~~

Take the matrix of multiplication by $\beta^{m-2d}$ on the power basis. If $j$ conjugates have modulus greater than one, its $`j`$th exterior power has spectral radius $e^{(m-2d)H}$. Its largest entry in absolute value is at least this divided by $\binom dj$, by the maximum row sum bound. Completing the corresponding minor with columns of the identity produces $d$ powers $`\beta^{i_a}`$ from the first $d$ sites and the sites $m-2d,\ldots,m-d-1$ whose coordinate determinant is at least $2^{-d}e^{(m-2d)H}$ in absolute value.

Apply Hadamard to the matrix $`\lambda(w\beta^{i_a+l})`$ with $`0\le l<d`$. Its determinant in absolute value is that coordinate determinant times $`\prod_z|w_z|`$, by unimodularity of the pairing and the determinant of multiplication by $w$. This proves (3), since $`H<1`$.

More generally if $`\|w\|_*\le r_1`$ and $`\|w'\|_*\le r_2`$ for positive $`r_1,r_2`$, then

~~~math
          \prod_z\max(|w_z|/r_1,|w'_z|/r_2)
                           \le (C\sqrt d)^d e^{-mH}.                \tag{4}
~~~

Apply (3) to $`w/r_1+e^{i\theta}w'/r_2`$, take logarithms and average in $\theta$ by Jensen's formula. A component zero in both vectors makes the conclusion immediate.

For the binary denominators put

~~~math
 \begin{aligned}
       u_z&=|\ln|z||,\qquad
       R_z=\max(1,|z|^m)\min(m,1/u_z),
       \\ S&=\prod_z R_z=e^{mH}\prod_z\min(m,1/u_z),
       \qquad V=r^d e^{-mH}.
 \end{aligned}
~~~

Use $1/0=+\infty$ and count complex pairs twice. Geometric summation gives $`|b_z|\le C R_z`$. One expanding and one contracting conjugate each have $`u_z\ge H/d`$ since $\beta$ is a unit. Consequently

~~~math
          S\le e^{mH}m^{d-2}(d/H)^2,\qquad S\ge e^{mH}.              \tag{5}
~~~

Here $1/H\ll(\ln(2d))^3$ by the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) and finiteness at bounded degree.

### Iterating the division

Suppose $`\xi\in D_T`$ already has a representation $\pi(w)/\bar b$ with $`\|w\|_*\le r/t`$, starting with $t=1$. Put $Z=\min(T,8nt)$. Choose a prime $`Z/8<k\le Z`$ not dividing $Nb$, the field norm of $b$. This is possible since $`0<|Nb|\le m^d e^{mH}<2^{2n}`$ by (2). The [elementary prime product estimate](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#returning-to-a-single-subset-sum) gives a product at least $2^{Z/2-o(Z)}$ in this interval, using $\lfloor Z/8\rfloor$ in that proof and $Z\ge8n$.

Represent $k\xi=\pi(w')/\bar b'$ at radius $r$. The element $k b'w-bw'$ belongs to $O$. By (4) and (5) its absolute norm is at most

~~~math
       (C\sqrt d\,r(1+k/t))^d S e^{-mH}
                   \le (C\sqrt d)^d (d/H)^2 m^{-2}<1 .               \tag{6}
~~~

The last inequality is uniform by (2) for small enough $c$. Hence $k b'w=bw'$. Multiplication by $b$ is invertible modulo $kO$. Since both $b(w'/k)$ and $k(w'/k)$ are in $\Lambda$, it follows that $w'/k\in\Lambda$. We have obtained a representation of $\xi$ with denominator $b'$ and numerator of norm $`\|\cdot\|_*`$ at most $r/k$.

If $Z=T$ this proves the upper inclusion in (1). Otherwise replace $t$ by $k>nt$ and repeat. This terminates and proves (1) with constants independent of the number of scales.

## Counting ratios uniformly in the degree

Write $B(d)=d\ln(2d)$. The next estimates compare counts up to a factor $\exp(CB(d))$. By (3), distinct lattice points of $\Lambda$ have distance in $`\|\cdot\|_*`$ at least $e^{mH/d}p^{-1/d}/(C\sqrt d)$. Packing disjoint balls in this norm on the real $d$-dimensional space gives, for $t\ge1$,

~~~math
       \#\{0\ne w\in\Lambda:\ \|w\|_*\le r/t\}
                     \le (C\sqrt d)^d pV t^{-d}.                     \tag{7}
~~~

Indeed a nonempty count forces the radius to be at least the separation since zero is also a lattice point. The binary denominator count is at most $C^d S$ by [box packing (5)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#a-bound-uniform-in-the-lifted-degree). Equations (1) and (7) give

~~~math
                         \delta_T\le e^{CB(d)} SV T^{-d}.             \tag{8}
~~~

Assume henceforth $`D_T`$ nonempty. Then (7) and (1) also give

~~~math
                 pV\ge (T/(C\sqrt d))^d,\qquad
                 p/(m^d e^{mH})=(64n)^d pV .                        \tag{9}
~~~

In particular binary readings are distinct on reduction whenever distinct in $O$, since every nonzero difference has absolute norm at most $m^d e^{mH}$. We prove

~~~math
                        \boxed{\mu\ge e^{-CB(d)}SV.}                 \tag{10}
~~~

### Many numerators and large denominators

By the [uniform binary lower bound (6)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff) we have at least $S e^{-CB(d)}$ distinct binary readings. We may retain this lower bound with another absolute constant while requiring

~~~math
                             |Nb|\ge S e^{-CB(d)}.                  \tag{11}
~~~

To see this, bin each nonzero reading according to the integers $`j_z\ge0`$ with

~~~math
              e^{-j_z-1}< |b_z|/(C R_z)\le e^{-j_z}.
~~~

By (5) of the box packing argument the number in a bin is at most $`C_1^d S e^{-\sum j_z}`$, absorbing the additive one by the integral norm lower bound on a nonempty bin. Summing over $`\sum j_z>J`$ costs at most $`C_2^d S e^{-J/2}`$ by geometric series. Take $J$ a large constant times $B(d)$. Dropping zero is harmless since $S\ge e^{mH}$ and $mH\gg m/(\ln(2d))^3$.

For numerators use all the nonzero points of $\Lambda$ in the box of radii

~~~math
                W_z=\frac{|P'(z)|}d r\min(1,|z|^{-m}).
~~~

By $`\lambda(u)=\sum_z u_z/P'(z)`$ every such point satisfies $`\|w\|_*\le r`$. None reduces to zero, since $w\in O$ with these small first $d$ pairings must vanish by unimodularity. The product of the radii is $`|\mathop{\rm disc} P|V/d^d`$. In embedding coordinates the covolume of $\Lambda$ equals $`2^{-r_2}|\mathop{\rm disc} P|^{1/2}/p`$ where $`r_2`$ counts pairs of nonreal conjugates, by the Vandermonde determinant. Translate a box of half the radii to contain at least its mean number of points and subtract one of them. This proves a lower bound $pV e^{-CB(d)}$ for the nonzero count by (9). We also have $`\prod W_z\le V e^{CB(d)}`$, since Hadamard gives $`|\mathop{\rm disc}P|\le d^d e^{2(d-1)H}`$.

### Removing large common ideal factors

Let $R$ be the full ring of integers of the field. By (2) the discriminant bound just used is less than $p$ for large $n$. Thus $p$ does not divide $[R:O]$ and reduction extends to $R$ with kernel $\mathfrak p$ of norm $p$. Indeed $O/pO\cong R/pR$. The extension to $R$ of the kernel on $O$ is $\mathfrak p$. Since the kernel on $O$ sends $\Lambda$ into $O$, we have $\mathfrak p\Lambda\subset R$.

For each pair above form the integral ideal

~~~math
                          I=bR+w\mathfrak p .
~~~

If an integral ideal $J$ divides $I$, then $b\in J$ and $w\in J\mathfrak p^{-1}$. The nonzero elements of the respective lattices have absolute norm at least $\mathrm N J$ and $\mathrm N J/p$. Applying box packing separately with the radii $`CR_z`$ and $`W_z`$ gives at most

~~~math
                  e^{CB(d)} S pV/(\mathrm N J)^2
~~~

pairs for this $J$. Again a nonempty count absorbs each additive one. The sum of $(\mathrm N J)^{-3/2}$ over integral ideals is at most $\zeta(3/2)^d$ by the Euler product. Thus the count with $\mathrm N I>Y$ is at most $Y^{-1/2}e^{CB(d)} S pV$. Taking $Y=\exp(C' B(d))$ with $C'$ sufficiently large leaves at least $e^{-CB(d)} S pV$ pairs with $\mathrm N I\le Y$.

Equal ratios $\pi(w)/\bar b=\pi(w')/\bar b'$ force $b'w=bw'$ by the argument of (6) with $k=t=1$. Fix one pair in such a fiber. Every other denominator satisfies $b'I\subseteq bR$ because $b'w\mathfrak p=bw'\mathfrak p$. Therefore distinct denominators differ by a nonzero element of $bI^{-1}$ of absolute norm at least $`|Nb|/\mathrm N I\ge S e^{-CB(d)}`$ by (11). Packing in the original denominator box bounds the fiber by $e^{CB(d)}$, since $b'$ determines $w'$. This proves (10).

## The exponent and the remaining length

From (8) and (10) we have

~~~math
         \delta_T\le e^{CB(d)}\mu T^{-d},\qquad
         \mu\ge e^{-CB(d)}(64mn)^{-d}.
~~~

For $T\ge n^s$ and $1\le s\le2$ it follows that

~~~math
                    \delta_T\le e^{CB(d)} (64L)^d\mu^{1+s/2}.
~~~

Choose $c$ in (2) sufficiently small in terms of $\epsilon$. As $L$ is fixed, the prefactor is at most $n^\epsilon$ eventually. For $`\mu\le E_c(n)`$ use $`D_T\subseteq U`$. This proves the theorem.

The stronger bound retaining all radii is

~~~math
         \frac{\delta_T}{\mu^2}
             \le e^{CB(d)}\left(\frac{64n}{T}\right)^d
                    \prod_z \max(1,m u_z)                           \tag{12}
~~~

whenever $`\mu>E_c(n)`$. It follows by dividing (8) by (10) squared. For example, if at most $\gamma d$ roots are off the unit circle, $0\le\gamma\le1$, then $T\ge\max(8n,n^{1+\gamma})$ gives $`\delta_T\le n^\epsilon\mu^2`$ with a suitable $c$. In fact only the roots with $`u_z>1/m`$ need be counted.

For comparison, at any fixed unit below the cutoff, with $h$ roots off the unit circle, (1) gives for every fixed $A>1$ and $8n\le T\le n^A$

~~~math
          \frac{\delta_T}{\mu^2}\asymp_{P,L} n^h(n/T)^d .             \tag{13}
~~~

Indeed [the fixed-unit proof](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#a-matching-lower-bound-at-every-fixed-polynomial) applies unchanged to any of these polynomial precisions. The strict measure slack keeps $pV/T^d$ exponentially large. In particular the factor $n^h$ at $T=8n$ cannot be removed at any such unit. For the specific target $`\delta_T\le n\mu^2`$ the changeover at a fixed polynomial is therefore within constant factors of

~~~math
                            n^{1+(h-1)/d}.
~~~

### When only two conjugates are off the circle

There is a uniform conclusion even when the degree varies. For any fixed $`0<\eta<1`$ choose $c$ sufficiently small in terms of $\eta$. On every input with $`\mu>E_c(n)`$ whose lift in (2) has just two conjugates off the circle, we have

~~~math
     \delta_T\le n\mu^2
          \quad\text{for }\quad
       \max(8n,n^{1+(1+\eta)/d})\le T\lt p .
~~~

Indeed use (12) with the product bounded by $m^2$, and absorb $64^d L^2e^{CB(d)}$ into $n^\eta$ using (2). At any fixed such polynomial the inequality fails eventually for $`8n\le T\le n^{1+(1-\eta)/d}`$ by (13). Thus the extra factor $n^{1/d}$ in the length has a definite origin even with every change of denominator allowed.

By the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md), at sufficiently large $L$ all these lifts have $\ln d\gg L^{1/3}\ln L$. Indeed $`H<(\ln2)/L`$ first forces $d$ to tend to infinity by bounded-degree finiteness, then $\ln d/\ln\ln d\gg L^{1/3}$. Consequently the uniform conclusion for two off-circle conjugates holds at

~~~math
                      T=\left\lceil n^{1+\exp(-c_0 L^{1/3}\ln L)}
                                                \right\rceil
~~~

for some absolute $`c_0>0`$, at every sufficiently large bit length for each such fixed $L$. The open issue is to obtain the exponent two at linear length for one fixed $L$ with no restriction on the roots.
