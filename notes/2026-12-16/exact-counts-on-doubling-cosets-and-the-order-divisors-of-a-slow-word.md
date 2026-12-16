# Exact counts on doubling cosets and the order divisors of a slow word

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$ of order $r>1$, and $H=\langle x\rangle$. For an exponent mask $I\subseteq\mathbb Z/r\mathbb Z$, write $Y_I(x)$ for the number of subset sums of the $x^i$ at the sites $i\in I$. Two estimates use the multiplicative order at every prime. One gives exact endpoint counts over doubling cosets and applies to every individual mask. The other uses divisors of the order at the original consecutive width.

## Exact convolution over cosets

Let $k$ be the least positive integer with $2^kH=\pm H$. Take independent fair binary digits on the concatenation of the lists $H,2H,\ldots,2^{k-1}H$. Write $\sigma=1$ if $2^kH=H$, and $\sigma=(-1)^r$ otherwise. For each $z\in\mathbb F_p$ the exact number of words ending there is
~~~math
          \frac{2^{kr}-\sigma}{p}+\sigma\,\mathbf1_{z=0}.               \tag{1}
~~~
In fact, at each nontrivial additive character, multiply $1+\zeta^u=(1-\zeta^{2u})/(1-\zeta^u)$ over all sites, where $\zeta$ is the corresponding primitive $p$th root. The numerator and denominator telescope over the cosets. Reversing the sign on $H$ gives the factor $(-1)^r\zeta^{-\sum_{h\in H}h}=(-1)^r$, since $r>1$ and $\sum_{h\in H}h=0$ in the field. The unnormalized Fourier coefficients away from zero are therefore precisely $\sigma$. Fourier inversion proves (1).

The collision entropy of the concatenation is exactly
~~~math
                \ln p-\ln\big(1+(p-1)2^{-2kr}\big).
~~~
The correction is at most $1/(p-1)$ because $2^{kr}\equiv \sigma\bmod p$. Shannon entropy is at least collision entropy and the sum of the entropies of the individual independent block outputs is an upper bound for the entropy of their sum. Each block has the same entropy, giving the lower bound above divided by $k$ on the Shannon entropy of one cycle.

For a nonempty $I$ of size $m$ let $H_1(I)$ be the Shannon entropy of its fair word output. Then
~~~math
       \ln Y_I\ge H_1(I)\ge
          \frac{m}{kr}\left[\ln p-\ln\big(1+(p-1)2^{-2kr}\big)\right].
                                                                        \tag{2}
~~~
Indeed the Shannon entropy of a sum of independent variables, viewed as a function of the retained sites, is submodular. Adding one bit increases entropy by its mutual information with the new sum, which can only decrease if additional independent bits are already present in the sum. Expand each $H_1(I+j)$ in any common order on the whole cycle. Each marginal entropy increment is at least the corresponding increment for the full prefix of that order. Summing over the $r$ translates counts each full-cycle increment $m$ times, and the entropies of all translates agree by scalar multiplication. Thus $rH_1(I)\ge m H_1(H)$, giving (2).

In particular for $n=\lceil\log_2 p\rceil\le r$ and $kr\le Cn$ this gives at least $\exp((\ln2/C-o(1))m)$ sums on every mask, at every such prime. It also applies when $2^kH=-H$ and the minus sign first appears halfway around the orbit on cosets. The case $2^{kr}=p-1$, $\sigma=-1$ has an empty zero fiber, as (1) specifies.

## Two digit alphabets related by a scalar

The same cancellation works for any integers $1\le b<a<p$. Put $v=a/b\bmod p$, and let $k$ now be the least positive integer with $v^kH=\pm H$. Write $N_j(z)$ for the number of words with digits $0,\ldots,j-1$ on the common list $H,vH,\ldots,v^{k-1}H$ that end at $z$. With the sign $\sigma$ determined by $v^kH$ as before,
~~~math
         N_a(z)=\frac{a^{kr}-\sigma b^{kr}}{p}+\sigma N_b(z).
                                                                        \tag{3}
~~~
At every nontrivial character the ratio of the two transforms is a product of $(1-\zeta^{a u})/(1-\zeta^{b u})$. Since $a=bv$ in the field, its internal factors cancel and the remaining ratio is $\sigma$. This proves (3). If $\sigma=1$, its positive constant term is an integer, so every residue occurs at alphabet $a$. If $\sigma=-1$, each missing residue accounts for $(a^{kr}+b^{kr})/p$ words at alphabet $b$. Hence fewer than $p/2$ residues are missing, even for $a$ and $b$ arbitrarily close in ratio. If $C_j$ denotes the collision probability at alphabet $j$, Parseval gives $C_a-1/p=(b/a)^{2kr}(C_b-1/p)$.

For every mask of $m$ sites in one $H$ this gives an ordinary binary support estimate
~~~math
  \frac{\ln Y_I}{m}\ge \frac{\ln2}{kr\ln a}
       \max\!\left\{\ln(p/2),\
         \ln p-\ln(1+(p-1)(b/a)^{2kr})\right\}.
                                                                        \tag{4}
~~~
For the second entry of the maximum apply the Shannon and mask argument for (2) at alphabet $a$, using $C_b\le1$. For the first entry let $S$ be the full-period support at alphabet $a$. The support on $k$ cosets has size at most $|S|^k$, so $\ln|S|\ge k^{-1}\ln(p/2)$, with $\ln p$ replacing $\ln(p/2)$ if $\sigma=1$. On one $H$, take the lexicographically least word for every endpoint in $S$. Its restriction to any mask is lexicographically least among words with the same partial sum, since replacing just that subword would lower the whole word. The entropy of the uniform representative is $\ln|S|$. By the entropy chain rule each restriction has entropy at least the sum of the full-word conditional entropy increments at its sites. Summing over cyclic translates gives $r\ln|S_{I,a}|\ge m\ln|S|$, with $S_{I,a}$ the alphabet-$a$ support on $I$. Finally apply the sharp comparison $\ln Y_I\ge(\ln2/\ln a)\ln|S_{I,a}|$ on this same mask. The comparison covers arbitrary lists in an abelian group. [Digit-alphabet comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

## An all-prime bound using divisors of the order

Return to $n=\lceil\log_2 p\rceil\le r$. Put $s=r/n$ and $g=n^{-1}\ln Y_{[0,n)}(x)$. Along every sequence with $g\to0$ one has
~~~math
    s g\ \ge\ (2\ln2-o(1))\,
             \max_{\substack{m\mid r\\\varphi(m)\le1/g}}
                         \frac{m}{\varphi(m)} .                         \tag{5}
~~~
Here $\varphi$ is Euler's totient and $m=1$ is admissible. The error is uniform over the divisors. In particular if $s\to\infty$ and every prime up to $(1-\eta)\ln s$ divides $r$ for some fixed $0<\eta<1$, then on the original $n$ sites
~~~math
      \frac{\ln Y_{[0,n)}(x)}n\ge
        (2 e^\gamma\ln2-o(1))\,\frac{\ln\ln s}{s},                     \tag{6}
~~~
where $\gamma$ is Euler's constant. This is an unbounded improvement on the $1/s$ order estimate within this family, though its right side still decreases to zero.

To prove (5), the all-prime inverse estimate gives one monic irreducible nontorsion unit polynomial $P$ vanishing at $x$ modulo $p$, with $H=\ln M(P)\le g+O(e^{-c/g})$ and degree $d$ satisfying $d/n\ll g/\ln(1/g)$. Its bounds apply to ordinary binary words at the stated width. For small $g$ the polynomial is reciprocal by Smyth's lower bound on the measure of a nonreciprocal algebraic integer. In particular $P(x^{-1})=0\bmod p$. [Full-width inverse estimate (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For $m\mid r$ let $D_m=r\varphi(m)/m$. The monic polynomial $\Phi_m(T^{r/m})$ has degree $D_m$ and both $x,x^{-1}$ are roots. These are distinct for large $p$, and $P$ has no common root with it in characteristic zero. The resultant is a nonzero integer divisible by $p^2$, since the two distinct modular zeros give nullity at least two on reducing its multiplication matrix. Evaluating the resultant at the roots of $P$ gives
~~~math
       2\ln p\le D_mH+d\ln\|\Phi_m\|_1 .
~~~
The two-root argument also gives a totient bound for a frequency test at the shorter double-logarithmic width. Here it is combined with the joint degree and height estimate at the ordinary binary width. [Order-divisor resultant](../2026-12-14/near-maximal-frequency-counts-at-orders-with-small-totient.md#the-finite-resultant-test)

Every root of $\Phi_m$ has absolute value one, so $\ln\|\Phi_m\|_1\le\varphi(m)\ln2$. When $\varphi(m)\le1/g$, the degree cost is $O(n/\ln(1/g))=o(n)$. Divide by $n$, insert the bound on $H$, and use $(\ln p)/n\to\ln2$ to obtain (5). It follows already with $m=1$ that $g$ stays bounded away from zero if $s$ is bounded.

For (6) it suffices to consider sequences with $g=O((\ln\ln s)/s)$. The primorial $m$ through $(1-\eta)\ln s$ divides $r$ and satisfies $m=s^{1-\eta+o(1)}$ by the prime number theorem. Thus $\varphi(m)\le m\le1/g$ eventually. Mertens' product gives $m/\varphi(m)=(e^\gamma+o(1))\ln\ln s$. Substituting in (5) proves (6). For an arbitrary order with no hypotheses on its divisors, (5) still gives $sg\ge2\ln2-o(1)$ on slow sequences. Neither estimate supplies a fixed positive lower bound for every eligible multiplier at unbounded order ratio.

## A stronger bound from twisting a short polynomial

Put $U=\ln\ln r$, $T=r/\varphi(r)$, $s=r/n$, and
~~~math
 W=1+\sum_{\substack{q\mid r\\ q\ {\rm prime}}}\frac{\ln q}{q-1},
 \qquad Z=sW/T .
~~~
Whenever $s\to\infty$ and $s\ln Z=o(TW)$, at every prime and every order-$r$ generator,
~~~math
                 g\ge(2\ln2-o(1))\sqrt{\frac{\ln Z}{Z}}.                \tag{7}
~~~
In particular (7) applies whenever $\varphi(r)\asymp n$ and $s\to\infty$. Then $Z=(\varphi(r)/n)W\asymp W$ and $g\gg\sqrt{(\ln W)/W}$. For primorial $r$ we have $W\sim U$ and $T\sim e^\gamma U$, so in the range $s\ln s=o(U^2)$ this gives
~~~math
     g\ge (2e^{\gamma/2}\ln2-o(1))\sqrt{\ln s/s}.
~~~
One may replace $W$ throughout (7), both in its hypotheses and its conclusion, by any prescribed upper bound $\widetilde W$ with $W\le\widetilde W\le 2U$ for large $r$. In particular, using $\widetilde W=\max(W,U)$ gives the simpler lower bound $(2\ln2-o(1))\sqrt{T\ln s/(Us)}$ whenever $s\ln s=o(TU)$. If $s\ln(sU/T)$ is too large for direct application with this $\widetilde W$, this last assertion still follows by using $\ln s$ in place of $\ln Z$ in the choice of $\lambda$ below, since the target on such a sequence is $O(\sqrt{\ln s/s})$.

The cyclotomic minimum-determinant formula bounds the full prime prefix quotient $(W-1)/(T-1)$ below by $1/2$, giving $T\ll W$. Also $W\le(1+o(1))U$. Indeed the primes up to $\ln r$ contribute at most $\ln\ln r+O(1)$ by the prime number theorem with logarithmic error, and the remaining sum is at most $(\ln r)/(\ln r-1)$. Hence $Z\gg s\to\infty$. When $\varphi(r)\asymp n$ the hypothesis $s\ln Z=o(TW)$ follows from $T\asymp s$ and $W\gg s$. [Cyclotomic minimum-determinant formula (1)](../2026-12-15/the-exact-minimum-determinant-of-cyclotomic-relations.md) · [Prime number theorem with error term](https://kskedlaya.org/ant/chapter-11.html)

It suffices to consider a sequence with $g=O(\sqrt{(\ln Z)/Z})$, hence $g\to0$ and $v=\ln(1/g)\ge(1/2-o(1))\ln Z$. By the inverse estimate already cited, the lift in (5) satisfies the joint inequality $H+(d/n)(v-\ln v-O(1))\le g+O(g^3)$.

**Preserving the field under the relevant power.** Starting at an algebraic unit $u$ lifting $x$, fix a place above $p$ and, whenever the degree drops under the $r$th power, replace $u$ by $u'=N_{\mathbb Q(u)/\mathbb Q(u^r)}u$. For extension degree $e$, $(u')^r=(u^r)^e$, so $u'$ is nontorsion and still reduces to an $r$th root of unity. The latter reduction is in $\mathbb F_p$ since $r\mid p-1$. The product formula for absolute Weil height gives $h(u')\le e h(u)$ by writing the norm as a product of $e$ conjugates, and $\deg u'\le(\deg u)/e$. Thus logarithmic Mahler measure never increases. This descent terminates at $u$ of degree $d=\deg(u^r)$ and log measure $H$, still satisfying the joint inequality. Its scalar reduction $y$ has order $r'\mid r$. Evaluating $T^{r'}-1$ gives $\ln p\le r'H+d\ln2$. Hence $r'\gg n$, because $d=o(n)$ and $H=o(1)$, and $r/r'=O(s)$. The new minimal polynomial is reciprocal by Smyth, so $y^{-1}$ is a second distinct root.

If $d\le n^{1/4}$, (5)'s resultant at $r'$ before the coefficient-cost estimate gives $2\ln p\le\varphi(r')H+o(n)$. Indeed $\ln\|\Phi_{r'}\|_1\le 2^{\omega(r')}\ln(2r'+2)=r^{o(1)}$, by truncating the Möbius product for $\Phi_{r'}$. Here $\omega$ counts distinct prime divisors. The hypotheses imply $s=O(U^2)$, so $r=n^{1+o(1)}$. Since $\varphi(r')\le\varphi(r)$ this gives $g\ge(2\ln2-o(1))T/s$, which is stronger than (7) because $TW/(s\ln Z)\to\infty$. We now assume $d>n^{1/4}$.

**A short multiple and its extra zeros.** Write $Q=\Phi_{r'}$, $D=\deg Q$, and $\mathrm{rd}(Q)=|\operatorname{disc}Q|^{1/D}$. Set
~~~math
 k=\lfloor n^{1/8}\rfloor,\qquad \lambda=\sqrt{TW/(s\ln Z)},\qquad
 N=\lceil\lambda kD\rceil .
~~~
Thus $\lambda\to\infty$. Since $T\ll W$, this requires $W\to\infty$ and gives $\ln\lambda=O(\ln W)=o(W)$. There exists a nonzero $F\in\mathbb Z[X]$ of degree below $N$, divisible by $Q^k$, with
~~~math
 \frac{\ln\|F\|_1}{k}
 \le \frac{\ln(\lambda D/\mathrm{rd}(Q))+O(1)+O((\ln N)/k)}
              {2(\lambda-1)}
     +O((\ln N)/k)
 \le (1+o(1))\frac{W}{2\lambda}.                                      \tag{8}
~~~
To see this, let $A$ send an integer vector of $N$ coefficients to the coefficients of its remainder modulo the monic $Q^k$. This integral matrix maps onto $\mathbb Z^{kD}$, as its first $kD$ columns form the identity. Its integer kernel has Euclidean covolume $\sqrt{\det(AA^t)}$. In fact completing a lattice basis of the kernel by lifts of the standard output basis gives an integral basis of the domain. The projected volume of the lifts is the reciprocal of the product of nonzero singular values of $A$, giving the formula.

Multiply $A$ on the left by the square matrix $B$ evaluating the divided derivatives of orders $0,\dots,k-1$ at every root of $Q$, from the monomial basis of degrees below $kD$. Then $|\det B|=|\operatorname{disc}Q|^{k^2/2}$. This is the confluent Vandermonde identity with divided derivatives, obtained by letting each cluster of $k$ distinct evaluation points coalesce after taking successive divided differences. The surviving factors between two distinct roots are their differences to the power $k^2$. These derivatives of the remainder equal those of the original word, giving $BA$ with entries $\binom{j}{i}\zeta^{j-i}$ for column $0\le j<N$ and derivative order $i$. Each row norm is at most $\sqrt N(eN/i)^i$, with exponent-zero factor one. Hadamard and $\det((BA)(BA)^*)=|\det B|^2\det(AA^t)$ give, for kernel rank $l=N-kD$,
~~~math
 \ln\det(\ker_{\mathbb Z}A)
  \le\frac{k^2 D}{2}
        \left[\ln\frac{N}{k\,\mathrm{rd}(Q)}+O(1)+\frac{\ln N}{k}\right].
~~~
Indeed $\sum_{i<k} i\ln(k/i)=O(k^2)$. Minkowski's first theorem on the Euclidean ball in dimension $l$ gives a nonzero kernel vector of one-norm at most $O(N)(\det\ker_{\mathbb Z} A)^{1/l}$. This proves the first bound in (8). For the second, the cyclotomic discriminant formula gives $\ln(D/\mathrm{rd}(Q))\le\sum_{q\mid r'}\ln q/(q-1)<W$, where $q$ runs over primes, and $N\le n^{9/8+o(1)}$. [Cyclotomic determinant and discriminant](../2026-12-15/the-exact-minimum-determinant-of-cyclotomic-relations.md)

The polynomial $F$ might vanish at $u$. To avoid this, let
~~~math
  b=r'\Big/\prod_{\substack{q\mid r',\ q\ {\rm prime}\\ q\le(\ln r)/U}}q .
~~~
The removed product is $\exp(O((\ln r)/U))$, so $b=n^{1+o(1)}$ in logarithmic scale. For either $y_0=y$ or $y_0=y^{-1}$, all but $o(b)$ of the $b$th roots of unity $\xi$ in $\mathbb F_p$ make $y_0\xi$ primitive of order $r'$. Indeed for each small prime $q$ removed once, the $q$-part of $\xi$ has order less than the full $q$-part of $r'$. For the remaining primes $q\mid r'$ the fraction failing primitivity at $q$ is $1/q$. The reciprocal sum over $(\ln r)/U<q\le2\ln r$ is $o(1)$ by Mertens' theorem, and there are at most $(\ln r)/\ln(2\ln r)$ further primes.

Write $u_i$ for the $d$ algebraic conjugates of $u$ and take all complex $b$th roots of unity $\xi$. The $db$ products $u_i\xi$ are distinct since equality would give equal $r$th powers and $\deg(u^r)=d$. For each fixed $i$, the number of twists with $F(u_i\xi)=0$ is independent of $i$ by Galois symmetry. It is at most $N/d=o(b)$ since $d>n^{1/4}$. Hence
~~~math
     J_F=\prod_{\substack{i,\,\xi^b=1\\F(u_i\xi)\ne0}} F(u_i\xi)
~~~
is a nonzero rational integer with $\ln|J_F|\le db\ln\|F\|_1+NbH$. The upper bound uses the positive majorant $\|F\|_1\max(1,|u_i|)^N$ on each factor.

For the lower bound embed the splitting field in $\overline{\mathbb Q}_p$ and normalize $v_p(p)=1$. For either $y_0$ let $\tau$ be the unique $r'$th root of unity in $\mathbb Z_p$ reducing to $y_0$. The minimal polynomial $P_u$ satisfies $v_p(P_u(\tau))\ge1$. Thus the sum of $v_i=v_p(u_i-\tau)>0$ over conjugates reducing to $y_0$ is at least one. For each such $i$, at least $(1-o(1))b$ twists both survive in $J_F$ and have $\tau\xi$ of exact order $r'$. All $r'$th roots have distinct reductions and all $b$th roots lie in $\mathbb Z_p$. Hence for each of these twists $v_p(Q(u_i\xi))=v_i$, by the product over the simple primitive roots, and $v_p(F(u_i\xi))\ge k v_i$. The conjugates above $y,y^{-1}$ are disjoint. Summing both contributions proves $v_p(J_F)\ge(2-o(1))kb$, including primes ramified in the native unit field.

Comparing the two bounds gives
~~~math
 (2-o(1))\ln p
   \le (1+o(1))\lambda D H
          +(1+o(1))\,d\,W/(2\lambda).
~~~
We have $D\le\varphi(r)=ns/T$. Put $B_0=\sqrt{Z/\ln Z}$. Then $\lambda D/n\le B_0$ and $W/(2\lambda)=(\ln Z)B_0/2\le(1+o(1))(v-\ln v-O(1))B_0$. Divide by $n$ and apply the joint inequality to obtain (7). Its bound still tends to zero as $Z\to\infty$. A positive constant at unbounded order ratio remains open.

## Interpolation at every order

At all sufficiently large primes, for every $r\ge n$ and simultaneously every divisor $m$ of $r$, put
~~~math
 A_m=\frac{r\,\varphi(m)}{mn},\qquad
 W_m=1+\sum_{q\mid m,\ q\ {\rm prime}}\frac{\ln q}{q-1},
 \qquad Z_m=A_mW_m .
~~~
Then, with an absolute implied constant,
~~~math
 g\gg\min\!\left(1,\frac1{A_m},\sqrt{\frac{\ln(2+Z_m)}{Z_m}}\right).
                                                                        \tag{9}
~~~
Moreover on every sequence with $A_m\ln(2+A_m)/W_m\to\infty$,
~~~math
                    g\ge (2\ln2-o(1))/A_m .                           \tag{10}
~~~
In particular choosing $m=r$ uses $A_r=\varphi(r)/n$ and the actual prime-divisor sum $W=W_r$. The leading constant in (10) comes from the two distinct scalar order-$r'$ roots $y,y^{-1}$ after the descent. For $m=1$ these bounds include the unrestricted $1/s$ scale.

For any fixed $K>0$ this gives the following bound with no further condition on the order or its prime factors:
~~~math
 r\ge n,\quad \varphi(r)\le Kn \quad\Longrightarrow\quad
 \frac{\ln Y_n(x)}n\gg_K
          \sqrt{\frac{\ln\ln\ln n}{\ln\ln n}}
 \qquad(n\to\infty).
~~~
In fact $A_r\le K$, $W_r\ll1+\ln\ln r$, and $\varphi(r)\ge\sqrt{r/2}$ gives $r=O_K(n^2)$. Apply (9) using that $\ln(2+z)/z$ decreases for $z>0$. This statement concerns the ordinary consecutive binary positions at their original width.

Here are the uniform details of the extension, retaining the first estimate in (8) even when $\lambda$ approaches one. Write $A=A_m$, $W'=W_m$, $Z'=AW'$ and $L=\ln(2+Z')$. One has $A\ge\varphi(r)/n$ and $1/A\le m/\varphi(m)\ll W'$ by the determinant bound applied at $m$ (the case $m=1$ is immediate). For $r>n^4$, the elementary prime-power formula gives $\varphi(r)\ge\sqrt{r/2}$. Hence $1/A\le\sqrt2/n$, and $Y_{[0,n)}\ge n+1$ by adjoining a nonzero translate at each step until saturation. This proves (9) and (10) in this range.

Suppose $r\le n^4$ and consider any slow sequence $g\to0$. Use the descended $u$ as above, so $r'\mid r$, $r'\gg n$ and $\deg(u^r)=d$. For $m'=\gcd(m,r')$ take $Q=\Phi_{m'}(X^{r'/m'})$, allowing $m'=1$. Its degree $D=r'\varphi(m')/m'$ is at most $nA$, since $r/r'$ is divisible by every prime in $m$ missing from $r'$. This polynomial divides $X^{r'}-1$ and contains every primitive $r'$th root. With $b'=r'/m'$, the derivative formula for $\Phi_{m'}(X^{b'})$ gives $|\operatorname{disc}Q|=(b')^D|\operatorname{disc}\Phi_{m'}|^{b'}$ by multiplying the absolute derivatives at all roots, each of modulus one. Consequently $\ln(D/\mathrm{rd}(Q))=\ln(\varphi(m')/\mathrm{rd}(\Phi_{m'}))\le W'$.

When $d\le n^{1/4}$ use the two modular roots directly in the resultant. Since $\ln\|Q\|_1=\ln\|\Phi_{m'}\|_1\le r^{o(1)}=n^{o(1)}$, this gives $2\ln p\le D H+o(n)$, which implies (9) and (10) on such slow sequences. For $d>n^{1/4}$ allow any parameter
~~~math
       1+n^{-1/32}\le\lambda\le C(1+W')
~~~
with fixed $C$. In particular $\ln\lambda=O(W')$. Again use $k=\lfloor n^{1/8}\rfloor$ and $N=\lceil\lambda kD\rceil$. Now the twisting group can be smaller than $r'$ by the factor $\exp(O((\ln r)/\ln\ln r))=n^{o(1)}$, so its size $b$ satisfies $b\ge r'n^{-o(1)}$. Since $D\le r'$ and $r\le n^4$, we still have $N/(db)\ll (\lambda k/d)n^{o(1)}=o(1)$ and $(\ln N)/k=o(1)$. Primitive twists are simple roots of this $Q$ with distinct reductions because $p\nmid r'$. The same nonvanishing product and the first bound in (8) give uniformly
~~~math
 (2-o(1))\frac{\ln p}{n}
       \le (1+o(1))\lambda A H+
            O\!\left(\frac dn\frac{W'}{\lambda-1}\right)+o(d/n).
                                                                        \tag{11}
~~~
The ceiling in $N$ contributes at most $H/(kn)$. Here and in the small-degree case $H+(d/n)(v-\ln v-O(1))\le g+O(g^3)$.

To prove (9), suppose it fails along a sequence. Put $B=1+A+\sqrt{Z'/L}$, so failure means that $gB\to0$, in particular $g\to0$. The bound $v-\ln v-O(1)\gg L$ follows from $B\ge\sqrt{Z'/L}$ when $Z'$ is large and from $v\to\infty$ when $Z'$ is bounded. Take
~~~math
       \lambda=1+\max\!\left(n^{-1/32},\sqrt{\frac{W'}{A L}}\right).
~~~
The upper range on $\lambda$ follows from $1/A\ll W'$. Then $\lambda A\ll B$ and $W'/(\lambda-1)\le\sqrt{Z'L}\le B L$. In (11) the right side is $O(Bg)$, giving the contradiction. All inputs and divisors were arbitrary, proving uniformity.

There is also a restriction on the degree in the range $\varphi(r)\asymp n$. If $g\to0$, then even the descended unit must have degree $d=n^{1-o(1)}$. Indeed $r=n^{1+o(1)}$ by $r/\varphi(r)=O(\ln\ln r)$. The two-root resultant gives $2\ln p\le\varphi(r')H+d\ln\|\Phi_{r'}\|_1$. Its first term is $o(n)$ and $\ln\|\Phi_{r'}\|_1\le n^{o(1)}$. This forces $d\ge n^{1-o(1)}$, while the inverse estimate gives $d\le n$. In particular, degrees $d\le n^{1-\epsilon}$ for any fixed $\epsilon>0$ give a positive exponent uniformly in this order range.

For (10) the hypothesis forces $A\to\infty$. It suffices to treat $g=O(1/A)$, so $v-\ln v-O(1)\ge(1-o(1))\ln A$. Take
~~~math
        \lambda=1+\max\!\left(n^{-1/32},\sqrt{\frac{W'}{A\ln A}}\right).
~~~
This tends to one and $W'/(\lambda-1)=o(A\ln A)$. Thus (11) gives $2\ln2-o(1)\le(1+o(1))A g$, as claimed. All the estimates concern the original binary support at each mark. Even their maximum over the divisors can decrease to zero along the currently unresolved orders.
