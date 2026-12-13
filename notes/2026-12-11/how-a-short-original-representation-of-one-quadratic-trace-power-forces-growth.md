# A short original representation of one quadratic trace power forces growth

Let $n=\lfloor\log_2p\rfloor$. Write $Y_n(x)$ for the number of distinct binary sums of $1,x,\ldots,x^{n-1}$, and $K_n(x)$ for the inverse probability that two independent fair binary words have the same sum. Thus $Y_n(x)\ge K_n(x)$. An integer polynomial $U$ of degree below $n$ and coefficient one-norm at most $s$ is a representation with at most $s$ original additions or subtractions. Sites may repeat.

Fix $A>0$. On one set of primes of relative natural density one, the following hold at every sufficiently large prime, simultaneously for the stated parameters and all $x\ne0,\pm1$.

1. Suppose one actually observes $(x^2-2)^j=U(x)$ with $1\le s\le n$ and $64\ln^3(2s)\le j\le n^A$. Then
   ```math
         K_n(x)\gg_A\frac{p}{n^{O_A(1)}\,2^s\binom{n+s}{s}}.            \tag{1}
   ```
   In particular a return with cost $s=o(n)$ forces $p^{1-o(1)}$ ordinary subset sums. At cost one the bound $p/n^{O_A(1)}$ holds starting at $j=1$.
2. If the returning value is an ordinary subset sum, with any of the $n$ sites allowed, then
   ```math
      64\ln^3(2n)\le j\le n^A,\quad (x^2-2)^j\in S_n(x)
      \quad\Longrightarrow\quad
      Y_n(x)>\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p}.                    \tag{2}
   ```
   Here $S_n(x)$ denotes the set counted by $Y_n(x)$. For a binary witness with at most $\rho n$ ones, fixed $0<\rho<1/2$, the lower bound in (1) also improves to $p^{1-H_2(\rho)-o(1)}$, where $H_2$ is binary entropy in bits.

The hypotheses concern a single transformed power. The size of the transformed subset-sum set is unrestricted. The same bounds hold for $(2-\epsilon x^a)^j$ with $`\epsilon\in\{-1,1\}`$, $1\le a\le n^A$ and $\epsilon x^a\ne1$. For (2) one may also change the overall sign of the target.

## Jensen's bound for a return in characteristic zero

Let $y$ be any nonreciprocal algebraic unit. Suppose $(2-\epsilon y^a)^j=U(y)$ with $a,j\ge1$ and $`\|U\|_1\le s`$. Then
```math
                                 j<64\ln^3(2s).                         \tag{3}
```
There is no restriction on the exponents of $U$ other than being nonnegative. In particular the bound is independent of its degree and of the degree and Mahler measure of $y$.

Put $F(T)=(2-\epsilon T^a)^j-U(T)$ and $L=\ln(2s)$. We may assume $j\ge64L^3$. Then $2^j>2s$ and the constant term of $F$ has absolute value at least $2^j-s$. Jensen's formula bounds the sum of the negative logarithmic radii of the roots of $F$ (with multiplicities) by
```math
  -\ln(1-s/2^j)
  +\int_0^{2\pi}\ln\!\left(1+s|2-e^{it}|^{-j}\right)\frac{dt}{2\pi}. \tag{4}
```
Indeed the circle mean of $\ln|2-\epsilon e^{ia\theta}|$ is $\ln2$; rotation and the power map preserve angular measure. Since $y$ is a unit root of $F$, its conjugates contribute $\ln M(y)$ to the sum on the left.

For $v=\mathop{\mathrm{dist}}(t/2,\pi\mathbb Z)$, we have $\ln|2-e^{it}|=\tfrac12\ln(1+8\sin^2 v)\ge(\ln3)\sin^2 v\ge c v^2$, where $c=4\ln3/\pi^2$. The variable $v$ is uniform on $[0,\pi/2]$. Split its integral at $v_0=\sqrt{L/(cj)}$. Below $v_0$ the logarithm is at most $L$. Above it use $s e^{-cjv^2}$ and the Gaussian tail bound $e^{-cjv_0^2}/(2cjv_0)$. Extending that tail to infinity bounds the integral in (4) by
```math
                 \frac{L^{3/2}+1/(4\sqrt L)}{\sqrt{j\ln3}}.
```
At $j\ge64L^3$ this is below $25/128$, using $L\ge\ln2>2/3$ and $\ln3>1$. Also $j\ln2\ge18L$, so $s/2^j<1/64$ and $-\ln(1-s/2^j)\le1/63$. Their sum is below $3/13\le\ln(13/10)<\ln\theta$, where $\theta$ is the real root of $T^3-T-1$. Smyth's lower bound $\ln M(y)\ge\ln\theta$ gives the contradiction. [Smyth, *On the product of the conjugates outside the unit circle of an algebraic integer*](https://doi.org/10.1112/blms/3.2.169)

## The sharp reciprocal bound

For a reciprocal algebraic unit $y$ with $\epsilon y^a\ne1$, there is a conjugate $u$ with $|u|\le1$ and $|2-\epsilon u^a|\ge\varphi$, where $\varphi=(1+\sqrt5)/2$. Hence any return has $j\le\ln s/\ln\varphi$.

Put $z=\epsilon u^a$, $r=|z|\le1$ at an inside conjugate. If $R=\max_{|u|\le1}|2-\epsilon u^a|<\varphi$, then $2-R\le r\le1$ and
```math
  \frac{|1-z|^2}{r}\le\frac{R^2-2+r^2}{2r}<1 .
```
Indeed the maximum on that interval is at an endpoint. The function increases when $R^2\le2$ and is convex otherwise. The endpoint bounds are $(R-1)^2/(2-R)$ and $(R^2-1)/2$, both below one. The left side is invariant under $u\mapsto 1/u$. At every conjugate it equals the modulus of the nonzero algebraic integer $(1-\epsilon y^a)^2/(\epsilon y^a)$ under that embedding. Its norm cannot have modulus below one.

For $a=2$, $\epsilon=1$, equality occurs at the signed golden units. At $R=\varphi$ the endpoint $r=1$ gives a strict inequality and equality at $r=2-R$ requires $z=2-\varphi$. The norm forces equality at every conjugate, giving precisely these four $y$. Also $\varphi^2-2=\varphi^{-1}$, and $\varphi^{-j}=(-1)^j(F_{j+1}-F_j\varphi)$ has an original representation of cost $F_{j+2}$. Thus the necessary cost $\varphi^j$ has the exact exponential rate.

Finally, cost one is impossible at any unit $y$ with $\epsilon y^a\ne1$, for every $j\ge1$. At an inside conjugate $u$, $|2-\epsilon u^a|>1$ by the triangle inequality and its equality condition, whereas a signed monomial there has modulus at most one. The zero word is impossible there as well.

## Prime-field bounds

For a fair signed difference $W$ of two binary words of length $n$, discard its identically zero case, of probability $2^{-n}$. Remove its leading sign and all factors at zero and all factors dividing $\epsilon T^a-1$, giving a monic polynomial $W_0$. Every remaining root is an algebraic unit, since stripping the lowest monomial from $W$ gives extreme coefficients of absolute value one. No removed factor can vanish at the eligible modular mark. Equations (3) and the reciprocal bound imply
```math
     \mathop{\mathrm{Res}}\big(W_0,(2-\epsilon T^a)^j-U(T)\big)\ne0 .
```
This also holds at cost one by the preceding paragraph. For the quadratic trace absorb the sign $(-1)^j$ in $U$. The factors of $W_0$ have all conjugates in $|z|<2$ by the leading-digit bound for signed differences. The log absolute resultant is consequently $O(n[aj+n+\ln(2s)])$, a fixed power of $n$ in the stated ranges.

Enumerate the witnesses $U$ of cost at most each $s$. Their number is bounded by $B_s=2^s\binom{n+s}{s}$ by stars and bars and the choice of signs. For ordinary binary words of weight at most $s$ use instead $B_s=\sum_{k=0}^s\binom nk$. At a prime in the dyad, the probability that at least one of these nonzero resultants is divisible by that prime bounds the excess collision probability for every qualifying $x$. For each $s$ the sum of these probabilities over the dyad is at most $B_s n^{O_A(1)}$, also after summing over all $a,j,\epsilon$. Divide each sum by $B_s$, add over $s\le n$ and apply Markov's inequality. Outside $o(2^n/n)$ dyadic primes, the excess for each $s$ is at most $B_s n^{O_A(1)}/p$. Adding the identical-word probability gives (1) and the binary-weight version. Summing the dyadic exceptions gives relative natural density one. At $s=o(n)$, $\ln B_s=o(n)$ uniformly along such a sequence.

For (2), suppose $Y_n(x)\le D(p)=\sqrt p/(\sqrt{\ln p}\ln\ln p)$. On a density-one set the averaged inverse gives a marked unit label with measure below $38/25$ and native binary support at most $2Y_n(x)$. The label list has size $\exp(O(n/\ln n))$. Retain the labels with native support at most $2D(2^{n+1})$. Fix one original binary representative per native value. For a given $a,\epsilon$ omit labels dividing $\epsilon T^a-1$ since none can mark this $x$. Whenever a modular original word represents the observed power, one of the fixed representatives has that same modular value. The norm of its difference from the transformed power is nonzero by (3) and the reciprocal bound, with log absolute value polynomial in $n$. Summing over all labels, representatives, signs and allowed powers removes only $2^{n/2+o(n)}$ primes per dyad. This proves (2). [Inverse estimate including the native representatives](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#bounding-the-mahler-measure-at-small-original-support)

The missing unconditional step is to produce such a return, or an independent positive exponent, at every candidate for slow original growth. Membership of $x^2-2$ itself in a short signed sum does not supply a return at the required power.

## A positive exponent as soon as the binomial expansion can be shortened in exponential rate

For every fixed $\eta>0,A>0$ there is $c_\eta>0$ such that the following holds on a set of primes of relative natural density one. Let $\mathop{\mathrm{ord}}_p(x)>n^2$ and $1\le s\le n$. If an integer polynomial $U$ of degree below $n$ and cost at most $s$ represents $(x^2-2)^j$ for some
```math
          1\le j\le n^A,\qquad j\ge (1+\eta)\log_3 s ,
```
then $Y_n(x)>p^{c_\eta}$. When $2j<n$ and $3^j\le n$, ordinary binomial expansion supplies an admissible representation of cost exactly $3^j$. Thus a hypothesis allowing this full cost holds for every multiplier. The theorem gives a uniform positive exponent as soon as the allowed cost is at most $3^{j/(1+\eta)}$. It trades the larger conclusion in (1) for a logarithmic return threshold.

To prove this, suppose $Y_n(x)\le p^c$ for sufficiently small fixed $c$. The density-one inverse used in (2) supplies a marked unit $y$ of degree $d<n$, with native support at most $2(2^{n+1})^c$ and large native collision probability at least $1/(2p^c)$. The order hypothesis excludes a cyclotomic label: if $y$ has order $q$, then the order of $x$ divides $q$, whereas $\phi(q)\gg q/\ln\ln(3q)$ and $\phi(q)=d<n$. The native atom bound $I(\ln M(y))\le c\ln2+o(1)$ makes $\ln M(y)$ arbitrarily small with $c$. In particular $y$ is reciprocal by Smyth. For $c=c(\eta)$ sufficiently small it has a conjugate $u$ in the closed unit disk with
```math
                             |2-u^2|>3^{1/(1+\eta)} .
```
Indeed conjugates of nontorsion units of height tending to zero equidistribute on the circle. Choose a small neighborhood of $i$; replacing an outside conjugate by $1/\bar u$ preserves a sufficiently small neighborhood by continuity and reciprocity. At this embedding $|U(u)|\le s$, so the hypothesized return is impossible in the number field. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

To exclude all modular shortcuts simultaneously, one must count the *values* of cost-$`n`$ representatives at the label. Here is the count explicitly. Fix a large integer $b$. For a coefficient vector $v$ with $`\|v\|_1\le n`$, divide each coefficient toward zero by $b$, writing $v=bw+r$, with $`\|w\|_1\le n/b`$ and $|r_i|<b$. The number of $w$ is at most $2^{\lfloor n/b\rfloor}\binom{n+\lfloor n/b\rfloor}{\lfloor n/b\rfloor}=\exp(O(n\ln(2b)/b))$. The evaluations of the remainder take at most $|S_n(y)|^{2b}$ values by expressing $r$ as a sum and a difference of $b$ binary layers each. Choose $b$ large and then $c$ sufficiently small so the total number of cost-$`n`$ values per retained label is at most $2^{n/2}$ for large $n$. For each such value choose a representative of **minimum** cost, to keep every cap $s$ valid. Only test a representative of cost $s_0$ against indices with $3^{j/(1+\eta)}\ge s_0$. Its difference from the tested power has nonzero norm by the embedding bound (also for the zero representative). Each norm has logarithm polynomial in $n$, the list has size $\exp(O(n/\ln n))$ and there are polynomially many indices. Deleting all prime divisors on the dyad costs $2^{n/2+o(n)}$ primes. This proves the claim.

This last argument also gives a distance law for all signed differences in a short transformed cube. Fix $\delta>0$ and take any nonzero signed polynomial $W$ of degree $j\le(1-\delta)n/\log_2 3$. If $W(2-x^2)$ has an original representation of cost at most $s\le n$, with $j\ge(1+\eta)\log_3(2s)+C_\eta$, then $Y_n(x)>p^{c_{\eta,\delta}}$ under the same order hypothesis. Choose $u$ with $r=|2-u^2|\ge r_0>\max(2,3^{1/(1+\eta)})$. The leading term gives $|W(2-u^2)|\ge r^j(1-1/(r-1))>s$ for a sufficiently large $C_\eta$. There are at most $O(2^{(1-\delta)n})$ tested differences. In the preceding count choose $b,c$ so the number of affordable values per label is at most $2^{\delta n/2}$. The total prime count is still $o(2^n/n)$.
