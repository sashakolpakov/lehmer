# A canonical quadratic trace order test at the original multiplier

For an odd prime $p$ and $z\in\mathbb F_p$, let $t_p(z)$ be the order of either root of $U^2-zU+1$ in $\mathbb F_{p^2}^\times$. The roots are inverses, so this gives one well-defined integer even at $z=\pm2$. Frobenius fixes or interchanges the two roots. Thus $t_p(z)$ divides $p-1$ or $p+1$.

Write $n=\lceil\log_2p\rceil$ and let $K_n(x)$ be the reciprocal probability that two independent fair binary words on $1,x,\ldots,x^{n-1}$ have the same sum. The number of distinct sums is at least $K_n(x)$. On a set of primes of relative natural density one, the following hold simultaneously at every sufficiently large prime.

1. There is an absolute $C$ such that for every $x$ of order at least $n$ and every nonzero integer $j$, writing $m=t_p(x^j)$, we have

   ~~~math
   m|j|\le \sqrt p\,\exp(-Cn/\ln n)
   \quad\Longrightarrow\quad
   K_n(x)>\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p}.                    \tag{1}
   ~~~

   In particular the criterion applies for $m|j|\le p^{1/2-\epsilon}$ with any fixed $\epsilon>0$. Both the split and nonsplit quadratic cases are included.

2. For every nonzero $x$, put $s=|j|$ and $w_n(s)=s[1+(s/n)\ln^2(2+s/n)]$. For every $m\notin\{3,4,5,6,10\}$ one has

   ~~~math
   K_n(x)\gg\frac{p}{m^2w_n(s)(\ln p)^2(\ln\ln p)^2}.                 \tag{2}
   ~~~

   In particular $w_n(s)\asymp s$ throughout $1\le s\le n$. At orders $5$ and $10$ the same estimate holds with the right side capped at $(10/7)^n$, and the cap can be removed for $n\le2s$. Orders $3,4,6$ give traces $-1,0,1$, respectively. For example at $|j|=1$, $m\le p^b$ with fixed $b<1/4$ and $m$ outside these five exceptions, (2) gives $K_n(x)\ge p^{1-2b-o(1)}$.

## The order test

For $m\ge3$ set $B_m(T)=\prod_{a\in(\mathbb Z/m)^\times/\{\pm1\}}(T-\zeta_m^a-\zeta_m^{-a})$. This is the monic integer minimal polynomial of the primitive trace, of degree $d_m=\varphi(m)/2$. The two primitive roots over a given trace are each other's inverse, so the displayed Galois conjugates are distinct. Set $B_1=T-2$, $B_2=T+2$ and $d_1=d_2=1$. At any order $m=t_p(z)$, the identity $B_m(z)=0$ holds modulo $p$. Indeed $m$ is prime to $p$, and any primitive $m$th root in the residue field lifts to a primitive complex root under a cyclotomic reduction.

On a dyad $X=2^{n-1}<p<2X$, outside a set of relative prime density zero, any violation of the conclusion of (1) has a catalogue source $\alpha$ reducing to $x$. There are $\exp(O(n/\ln n))$ possible minimal polynomials, of degree $d\le n$ and bounded log Mahler measure $H$. Each retained $\alpha$ is an algebraic unit with no nonzero power in $\mathbb Q^{\rm ab}$. [Square-root inverse and exclusion of abelian powers](an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md#no-abelian-power-at-a-small-binary-count)

Every root of $B_m$ is abelian and has absolute value at most two. Consequently $N_{\mathbb Q(\alpha)/\mathbb Q} B_m(\alpha^j)$ is a nonzero integer for both signs of $j$. Its logarithmic absolute value is at most

~~~math
                    d_m(d\ln 3+|j|H).
~~~

This follows by bounding each difference at an embedding $\sigma$ by $3\max(1,|\sigma(\alpha^j)|)$ and using that $\alpha$ is a unit. The prime $p$ divides this norm whenever $m=t_p(x^j)$. Summing the log bound over the catalogue and dyadic boxes with $m\le M,\ |j|\le J$ costs $\exp(O(n/\ln n))M^2J^2$ per box, including both signs and the factor $d$. Rounding the ends of a box to powers of two multiplies the product $m|j|$ by at most four. There are $O(n^2)$ boxes relevant to (1). For sufficiently large $C$ their total logarithmic prime weight is $o(X)$. Summing the corresponding exceptional prime counts over dyads proves (1).

## Exact native injectivity for primitive traces

For $\beta=\zeta_m+\zeta_m^{-1}$, at every width the binary words in $\beta$ are distinct precisely when $m\notin\{3,4,5,6,10\}$. A nonzero difference $D$ of binary words is a polynomial with coefficients $0,\pm1$. After trimming initial zero coefficients it has constant term $\pm1$. It cannot vanish at any nonzero complex number of modulus at most $1/2$, since the sum of the absolute values of its remaining terms is strictly less than one. It cannot vanish at a number of modulus at least two either, by applying the same argument to the reversed polynomial.

For odd $m\ge7$, take the integer $a=(m\pm1)/4$ using the sign which gives integrality. It is coprime to $m$, and the corresponding conjugate has absolute value $2\sin(\pi/(2m))<1/2$. For $m=2h\equiv2\pmod4$ with $m\ge14$, take the odd one of $(h\pm1)/2$. This $a$ is coprime to $m$ and gives $2\sin(\pi/m)<1/2$.

For $4\mid m$ and $m\ge8$, $\zeta_m\mapsto-\zeta_m$ is a cyclotomic automorphism because $1+m/2$ is coprime to $m$. It interchanges $\beta$ and $-\beta$. Writing $D(T)=E(T^2)+T F(T^2)$, the equality $D(\beta)=D(-\beta)=0$ therefore forces $E(\beta^2)=F(\beta^2)=0$. But one conjugate of $\beta^2$ equals $4\cos^2(2\pi/m)\ge2$. Both signed polynomials must vanish identically. The traces at $m=1,2$ are $\pm2$ and also give injectivity. The three exceptional integer traces have collisions. The two golden traces at $5,10$ satisfy $T^2+T-1=0$ and $T^2-T-1=0$, respectively, giving explicit binary word collisions.

All sufficiently large $m$ have a nonzero primitive trace conjugate of modulus at most $8\pi/m$. For $4\nmid m$ use the residues already constructed. For $m=4h$, use $a=h+1$ when $h$ is even, or $a=h+2$ when $h$ is odd. In either case $a$ is a unit modulo $m$ within two of $m/4$. The estimate follows from $|\sin u|\le |u|$.

## Every radical of a primitive trace

For every $m\notin\{3,4,6\}$ and every $s\ge1$, $B_m(T^s)$ is irreducible over $\mathbb Q$. For $m=1,2$ use Eisenstein at two. In the remaining cases $\beta$ has conjugates of both signs in the totally real field $F=\mathbb Q(\beta)$. For odd $m\ge5$ use the primitive residues $1$ and $(m-1)/2$. For $m=2h$ with $h\ge5$ odd, the negative of a primitive $m$th root is a primitive $h$th root, and the two trace orbits differ by a sign. For $4\mid m$, $m\ge8$, use the sign automorphism above. The two signs exclude both $\beta\in F^2$ and $\beta\in-4F^4$.

For a prime $q\ge3$, a putative $\gamma\in F$ with $\gamma^q=\beta$ is a nonzero algebraic integer, and every conjugate of $\gamma$ is real with modulus at most $2^{1/3}<\sqrt2$. Every conjugate of $\gamma^2-1$ is therefore in $(-1,1)$. Its integral norm must vanish, giving $\gamma=\pm1$, inconsistent with the signs of $\beta$. The binomial irreducibility criterion now makes $T^s-\beta$ irreducible over $F$. Each root $\alpha$ consequently has degree $s d_m$ over $\mathbb Q$, proving the assertion. [Capelli's binomial criterion, Theorem 8.1](https://arxiv.org/pdf/0904.3057#page=27)

For a binary word difference, write $D(T)=\sum_{a=0}^{s-1}T^a D_a(T^s)$. Since $1,\alpha,\ldots,\alpha^{s-1}$ are independent over $F$, $D(\alpha)=0$ holds exactly when each $D_a(\beta)=0$. For independent fair bits the residue classes use disjoint positions, so the native collision probability at $\alpha$ equals the product of the native collision probabilities at $\beta$ for the individual class lengths. In particular it is $2^{-n}$ outside the five exceptional orders, and is at most $(7/10)^n$ for the two golden orders by the abelian-unit estimate. At the golden orders the first native collision is at width exactly $2s+1$, by the signed minimal polynomial $B_m(T^s)$ of degree $2s$. [Native abelian-unit estimate](an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md#no-abelian-power-at-a-small-binary-count)

## Averaging the additional collisions at finite primes

It suffices to consider $s=|j|$ and replace $x$ by $x^{-1}$ when $j<0$. Indeed, reversing a word and multiplying its value by $x^{1-n}$ preserves the collision probability. Again take $X=2^{n-1}$. For each $m\notin\{3,4,6\}$, $s\ge1$ and signed word $D$ of width $n$ that does not vanish at a complex root of $B_m(T^s)$, the integer $R=|\operatorname{Res}(B_m(T^s),D)|$ is positive and satisfies

~~~math
                    \ln R\le d_m(s\ln n+n\ln2).
~~~

Every complex root of the first polynomial has modulus at most $2^{1/s}$, so each factor has magnitude at most $n2^{n/s}$. For a prime $p$, each distinct scalar root $w$ common to the two reduced polynomials contributes at least one to $v_p(R)$. Indeed the dimension of the kernel of multiplication by $D$ in the reduction of $\mathbb Z[T]/(B_m(T^s))$ equals the degree of the modular gcd and is at most the valuation of the integral determinant, by Smith normal form. This also works at repeated roots.

Draw $D$ as the difference of two independent fair binary words. Write $e_{p,m,s}(w)$ for the probability that $D$ is nonzero at the complex roots and $D(w)=0$ modulo $p$, taking this as zero if $B_m(w^s)\ne0$ modulo $p$. Irreducibility makes the native test the same at every root. The valuation bound gives

~~~math
       \sum_{X<p<2X}\ \sum_{w\in\mathbb F_p}e_{p,m,s}(w)
                  \ll m(1+s\ln n/n).
~~~

The pairs needed in this dyad have $m\le2X+1$. Sum the last bound divided by $m^2w_n(s)$ over these $m$ and all $s\ge1$. The $m$-sum costs $O(n)$. For $s\le n$, summing $(1+s\ln n/n)/w_n(s)$ costs $O(\ln n)$. For $s>n$, bound its summand by $O(n/s^2+(\ln n)/(s\ln^2(2+s/n)))$, whose sum also costs $O(\ln n)$ by integration. Thus the number of primes in the dyad with even one $e_{p,m,s}(w)>m^2w_n(s)n^2(\ln n)^2/X$ is $O(X/(n\ln n))$. Outside these primes the modular collision probability is at most its native value plus $m^2w_n(s)n^2(\ln n)^2/X$. This gives (2) and the stated bound at the golden orders.

## Fixed-degree finite-field traces

Here is an extension of (1). Fix a positive integer $h$. Suppose $y\in\mathbb F_{p^h}^{\times}$ has order $m$ and $[\mathbb F_p(y):\mathbb F_p]=h$. If $x^j=\operatorname{Tr}_{\mathbb F_{p^h}/\mathbb F_p}(y)$, then (1) holds with $C_h$ in place of $C$, on a density-one set of primes for this $h$.

For $m>1$, the class $c=p\bmod m$ has order $h$. Over the complex numbers form the monic polynomial of the Gaussian periods

~~~math
 R_{m,c}(T)=
 \prod_{a\in(\mathbb Z/m)^\times/\langle c\rangle}
       \left(T-\sum_{i=0}^{h-1}\zeta_m^{a c^i}\right).
~~~

The product allows repeated factors and is invariant under cyclotomic Galois, hence integral. Its degree is $\varphi(m)/h$, every root lies in $\mathbb Q^{\rm ab}$, and all roots have modulus at most $h$. Reducing a primitive root to $y$ shows that $R_{m,c}(x^j)=0$ modulo $p$. For fixed $h$, the number of possible classes $c$ for each $m$ is at most $2h^{\omega(m)}$. This follows by factoring $m$ into prime powers, whose unit groups are cyclic at odd primes and a product of at most two cyclic groups at two, one factor of order at most two. Since $m\ge(\omega(m)+1)!$, for $m\le2X+1$ this count is $\exp(O_h(n/\ln n))$. Only $m\le\sqrt{2X}$ are needed by the hypothesis. The same catalogue norm argument, with $\ln(h+1)$ in place of $\ln3$, proves the claim. At $m=1$ one has $h=1$ and the trace equals one, which is covered by the same argument with $R=T-1$.
