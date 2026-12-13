# Subset sums of products of two unrelated slow multipliers

Fix $0<\varepsilon<1$. There are constants $\delta,\kappa>0$ and a set of primes of relative density one with the following property. Put $n=\lfloor\log_2 p\rfloor$. For $u$ in a field let $\mu_{m,u}$ be the law of $\sum_{j=0}^{m-1}\xi_j u^j$ for independent fair bits $\xi_j$, let $S_m(u)$ be its support, and let $C_m(u)=\sum_v\mu_{m,u}(v)^2$ be its collision probability.

Suppose $x,y\in\mathbb F_p^\times$ each have order greater than $(\log p)\log\log p$, and
```math
 |S_n(x)|,\ |S_n(y)|\le p^\delta,\qquad
 x^i\ne y^j\quad\text{for all }0<|i|,|j|\le \log p .
```
For every $1\le s\le p^\kappa$, every $0<|a|,|b|\le p^\kappa$, and every solution $z\in\mathbb F_p^\times$ of $z^s=x^ay^b$, we have
```math
 C_n(z)\le p^{-1+\varepsilon},\qquad
 |S_n(z)|\ge p^{1-\varepsilon},\qquad
 \max_v\mu_{2n,z}(v)\le p^{-1+\varepsilon}.
```
In particular, if two multipliers have small support and avoid the stated short power relations, their product has at least $p^{1-\varepsilon}$ distinct ordinary subset sums at the original width. The estimates hold simultaneously for all the admissible parameters at each retained prime. All unmarked logarithms are natural.

## The two characteristic-zero estimates

For an algebraic unit $u$ let $d_u=[\mathbb Q(u):\mathbb Q]$, $h(u)$ be the absolute logarithmic Weil height and $H(u)=d_u h(u)$ the logarithmic Mahler measure. We use the following finite-word estimate for the minimal polynomial of $u$. For $H=H(u)>0$ and $t=(1-e^{-2H})^{1/2}$, put
```math
 I(H)=\tfrac12\bigl((1+t)\log(1+t)+(1-t)\log(1-t)\bigr).
```
The maximal probability of a length-$`m`$ atom at $u$ is at most $e^{-m I(H)}$. This also bounds $C_m(u)$, since the probabilities sum to one. The function $I$ increases from zero to $\log 2$. [Finite-word atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber).

Choose $B>0$ with $I(B)>(1-\varepsilon/4)\log 2$. The theorem on short multiplicative relations gives $0<\eta\le\min(B,1)$ such that if $\alpha,\beta$ are multiplicatively independent units with $H(\alpha),H(\beta)<\eta$, then every unit $\gamma$ with $\gamma^s=\alpha^a\beta^b$, $ab\ne0$ and $s\ge1$ satisfies $H(\gamma)>B$. Indeed the three classes form a minimally dependent triple modulo roots of unity. If $H(\gamma)\le B$, all three would be in the bounded-measure family of such triples, for which the positive measures are bounded away from zero. [Bounded Mahler measure in short multiplicative relations](bounded-mahler-measure-in-short-multiplicative-relations.md).

Take $\delta,\kappa>0$ sufficiently small that
```math
 \delta\log2\lt I(\eta),\qquad
 (1+\log_2 3)\delta<1,\qquad
 2(\log_2 3)\delta+5\kappa<\varepsilon/2 .
```

## Counting modular collisions by their norms

Fix a dyadic interval $Y<p\le2Y$. The width $n$ assumes at most two values in the interval. For each such width, take independent binary words $F,G$ with exponents $0,\ldots,n-1$, and put $D=F-G$. For a fixed algebraic unit $u$ define
```math
 e_{p,n}(u)=\Pr\bigl[D(u)\ne0,\ p\mid N_{\mathbb Q(u)/\mathbb Q}(D(u))\bigr].
```
For every reduction $\bar u$ at a prime above $p$,
```math
 C_n(u)\le C_n(\bar u)\le C_n(u)+e_{p,n}(u).
```
Indeed every equality at $u$ persists after reduction, and any additional equality makes its nonzero integer norm divisible by $p$. For each $D$ with $D(u)\ne0$, the product over embeddings gives
```math
 \log|N_{\mathbb Q(u)/\mathbb Q}(D(u))|
       \le d_u\log n+(n-1)H(u).
```
Each prime in the dyad contributes more than $\log Y$ to this logarithm. Taking expectation gives the uniform estimate
```math
 \sum_{Y\lt p\le2Y} e_{p,n}(u)
       \le \frac{d_u\log n+(n-1)H(u)}{\log Y}.
```
It counts rational primes once, irrespective of how many reductions of $u$ they admit.

## Lifting the slow multipliers

Let $k=\lfloor\delta\log_2(2Y)\rfloor+1$. For large $Y$, we have $k\le n$ and $2^k>(2Y)^\delta$. Thus if $|S_n(x)|\le p^\delta$, some two binary words on the first $k$ positions agree at $x$. On removing an initial power of the variable and adjusting the sign, their difference gives a monic polynomial of degree less than $k$, coefficients in $`\{-1,0,1\}`$ and constant coefficient $\pm1$, vanishing at $x$. Its complex roots are algebraic units. In fact, with $u_x=1+\lfloor\log_2|S_n(x)|\rfloor\le k$ the same argument supplies a host of width at most $u_x$ for $x$. Collect all roots of all such signed polynomials of width at most $k$ in one algebraic closure. The resulting set $\mathcal A_Y$ has at most $k3^k=Y^{(\log_2 3)\delta+o(1)}$ elements. Each $u\in\mathcal A_Y$ has $d_u\le k$ and $H(u)\le\frac12\log k$ by the bound of a polynomial's Mahler measure by its coefficient $\ell^2$ norm and multiplicativity under integral factorization.

For each $p$ fix one place of $\overline{\mathbb Q}$ above $p$, with residue field identified with $\overline{\mathbb F}_p$. Reducing the complete linear factorization of the signed polynomial gives some $\alpha\in\mathcal A_Y$ reducing to $x$ at this place, of degree at most $u_x$. The same place gives a lift $\beta$ of $y$ of degree at most $u_y=1+\lfloor\log_2|S_n(y)|\rfloor$. For each integer $m\ge1$, we have $m\le2\varphi(m)^2$ from the prime factorization, and
```math
 \frac{m}{\varphi(m)}
 =\prod_{q\mid m,\ q\text{ prime}} (1+q^{-1})(1-q^{-2})^{-1}
 \le \zeta(2)\sum_{j\mid m}j^{-1}
 \le \zeta(2)(1+\log m).
```
Hence $m\ll \varphi(m)\log(3\varphi(m))$. If a lift were a root of unity of order $m$, its degree $\varphi(m)\le u_x$ or $\varphi(m)\le u_y$ would bound its order by $O(u\log(3u))$ for $u=\max(u_x,u_y)$. Its reduction has order at most $m$. The constant is absolute, and $u\le k\le1+\delta\log_2(2Y)$. Choosing $\delta$ sufficiently small ensures $(\log p)\log\log p$ exceeds this bound for large $Y$. Thus both lifts are nontorsion.

For each $u\in\mathcal A_Y$ and either width, discard the primes in the dyad with $e_{p,n}(u)>\tfrac12(2Y)^{-\delta}$. The norm estimate bounds the sum of $e_{p,n}(u)$ by $O(\log\log Y)$ for one label and width. The total number of discarded primes is at most
```math
 Y^{(1+\log_2 3)\delta+o(1)}.
```
At a surviving prime $C_n(x)\ge |S_n(x)|^{-1}\ge p^{-\delta}$ by Cauchy–Schwarz. Hence
```math
 C_n(\alpha)\ge\tfrac12(2Y)^{-\delta}.
```
If $H(\alpha)\ge\eta$, the atom estimate would give $C_n(\alpha)\le e^{-nI(\eta)}$, contradicting the strict inequality $\delta\log2<I(\eta)$ for large $Y$. The same argument gives $H(\beta)<\eta$.

Suppose the two lifts, written $\alpha_1=\alpha,\alpha_2=\beta$, belong to the same rational line modulo roots of unity. Choose the primitive unit $\theta$ in the field generated by any nonzero power of a normalized unit on this line, and put $d_0=[\mathbb Q(\theta):\mathbb Q]$. The calculation for one rational line gives
```math
 \alpha_i^{t_i}=\zeta_i\theta^{m_i},\qquad
 t_i=d_{\alpha_i}/d_0\le u/d_0,\qquad
 0<|m_i|\ll (\log(3d_0))^3,\qquad
 \varphi(w_i)\ll (\log(3d_0))^{13},
```
where $w_i$ is the order of $\zeta_i$. Both implicit constants are absolute since $H(\alpha_i)\le1$. The last bound follows by applying the relative height inequality to the norm of $\alpha_i$ into $\mathbb Q(\theta,\zeta_i)$ over its cyclotomic subfield; the dependence on $t_i$ cancels. The calculation uses only algebraic units and their heights. [Bounds for the exponents and twists on one rational line](multiplicative-energy-of-the-set-of-slow-prime-field-multipliers.md#counting-the-units-on-one-rational-line).

Put $W=w_1w_2$. Since $w_i\le2\varphi(w_i)^2$, clearing the two twists gives
```math
 \alpha_1^{W t_1 m_2}=\alpha_2^{W t_2 m_1},\qquad
 0<\max(|W t_1 m_2|,|W t_2 m_1|)
 \ll u\,\frac{(\log(3d_0))^{55}}{d_0}\ll u.
```
The final constant is absolute since $d_0^{-1}(\log(3d_0))^{55}$ is bounded for $d_0\ge1$. Both exponents are nonzero. Reduction therefore gives a common-power relation of length at most $Cu$, where length means the larger of the two absolute exponents. Shrinking $\delta$ once more ensures $Cu\le Ck\le\log p$ for large $Y$, contradicting the common-power test in the statement. Thus the two lifts are independent.

This argument also gives tests in terms of the observed supports. For an absolute constant $C$, the order and common-power hypotheses can be replaced by both orders exceeding $Cu\log(3u)$ and exclusion of nonzero common powers of length at most $Cu$, where $u=1+\lfloor\log_2\max(|S_n(x)|,|S_n(y)|)\rfloor$. The proof above bounds the actual host degrees by $u$ while the exceptional-prime estimates continue to use the common upper bound $k$.

## Lifting the product and its roots

Write $T=\lfloor(2Y)^\kappa\rfloor$. For each ordered pair $\alpha,\beta\in\mathcal A_Y$, take all roots $\gamma$ of $X^s-\alpha^a\beta^b$ with $0<|a|,|b|\le T$ and $1\le s\le T$. They are units since each $\gamma$ and its inverse satisfy monic equations over the algebraic integers. The number of labels is at most
```math
  |\mathcal A_Y|^2(2T)^2\sum_{s=1}^T s
       \le Y^{2(\log_2 3)\delta+4\kappa+o(1)} .
```
Every such label has $d_\gamma\le sk^2$. Absolute height satisfies $s h(\gamma)\le |a|h(\alpha)+|b|h(\beta)$, hence $H(\gamma)\le k^2T\log k$. The norm estimate now gives
```math
 \sum_{Y\lt p\le2Y}e_{p,n}(\gamma)\le Y^{\kappa+o(1)} .
```
Discard the primes with $e_{p,n}(\gamma)>Y^{-1+\varepsilon/2}$ for at least one such label or width. Their number is at most
```math
 Y^{1-\varepsilon/2+2(\log_2 3)\delta+5\kappa+o(1)} .
```
Both exceptional counts have exponent strictly less than one. Summing over dyads and applying the prime number theorem leaves a set of relative prime density one.

At any surviving prime, use the independent lifts of the prescribed slow $x,y$ constructed above. Reducing the complete binomial factorization at the same place gives a root $\gamma$ reducing to each prescribed solution $z$ of $z^s=x^ay^b$. The short-relation theorem gives $H(\gamma)>B$. The collision estimate therefore gives, uniformly,
```math
 C_n(z)\le e^{-n I(B)}+Y^{-1+\varepsilon/2}
          \le p^{-1+\varepsilon}
```
for large $Y$. Cauchy–Schwarz gives $|S_n(z)|\ge1/C_n(z)$. To obtain the maximal atom at width $2n$, split the word into independent width-$`n`$ blocks. Since $z^n\ne0$, the map $u\mapsto (v-u)z^{-n}$ permutes the field for each fixed $v$. Therefore
```math
 \mu_{2n,z}(v)
   =\sum_u\mu_{n,z}(u)\mu_{n,z}((v-u)z^{-n})
   \le C_n(z).
```
In particular the min-entropy $-\log\max_v\mu_{2n,z}(v)$ is at least $(1-\varepsilon)\log p$.

## A fixed example at the full width

Let $\lambda=1.1762808\ldots$ be Lehmer's Salem number. On a set of positive prime density there are ten distinct residues given by its conjugates. At every one the ordinary width-$`n`$ support has size $p^{\log_2\lambda+o(1)}$. At each of the forty products of two conjugates from different reciprocal pairs the support has at least $p/(\log p\log\log p)$ elements, simultaneously for all forty. This example has its own input exponent $\log_2\lambda$, independent of the choice of $\delta$ in the general theorem.

Take primes splitting completely in the fixed splitting field. These have positive density by Chebotarev. At any conjugate, a nonzero signed word value of width $n$ has absolute norm at most $n^{10}\lambda^{n-1}<p$ for large $p$. Thus its finite and native word partitions agree. The interval bound at the real conjugate and the embedding lattice count give $\log |S_n|=n\log\lambda+O(\log n)$. The forty mixed products separate all binary words natively by the explicit conjugate calculation, so each has native collision probability $2^{-n}\le2/p$. [Lehmer conjugates and their forty products](every-mixed-product-of-two-lehmer-conjugates-separates-binary-words.md)

For each fixed product and each of the at most two widths in $Y<p\le2Y$, the norm estimate above yields $\sum_p e_{p,n}=O(1)$. Summing over the finite list retains this bound. Among the dyadic primes the number on which any of these errors exceeds $(\log Y)\sqrt{\log\log Y}/Y$ is $O(Y/(\log Y\sqrt{\log\log Y}))$. Removing them costs relative density zero, also among the splitting primes. The collision probability at each product is at most $2/p+(\log Y)\sqrt{\log\log Y}/Y\le(\log p)\log\log p/p$ for sufficiently large $p$. Its reciprocal gives the stated support bound. The ten input residues may all be required to have order exceeding $p^{1/3}$, by removing primes dividing some norm of $\lambda^j-1$ with $1\le j\le(2Y)^{1/3}$. The sum of the corresponding log norms on the dyad is $O(Y^{2/3})$.

## A single set of primes for subpower parameters

There is a set of primes $E$ of relative density one on which the following sequential form holds. Along any sequence $p\to\infty$ in $E$ suppose both marks have order greater than $(\log p)\log\log p$ and $x^i\ne y^j$ for all $0<|i|,|j|\le\log p$. The same conclusion holds under the smaller support-dependent thresholds $Cu\log(3u)$ and $Cu$ above. Assume $|S_n(x)|,|S_n(y)|=p^{o(1)}$. If $1\le s=p^{o(1)}$, $0<|a|,|b|=p^{o(1)}$, then every choice of $z^s=x^a y^b$ satisfies
```math
 \frac{\log |S_n(z)|}{\log p}\longrightarrow 1,\qquad
 \frac{-\log C_n(z)}{\log p}\longrightarrow 1,\qquad
 \frac{-\log\max_v\mu_{2n,z}(v)}{\log p}\longrightarrow 1 .
```

Indeed, let $E_j$ be the density-one prime set for $\varepsilon_j=1/(j+1)$. Choose increasing cutoffs $L_j\to\infty$ such that for every $X\ge L_j$ the proportion among primes up to $X$ lying outside $\bigcap_{i\le j}E_i$ is at most $1/j$. In $[L_j,L_{j+1})$ retain this intersection. For $L_j\le X<L_{j+1}$ every excluded prime up to $X$, except possibly those below $L_1$, lies outside the current intersection. This proves density one. For each fixed $i$, the resulting $E$ is eventually contained in $E_i$. The order and common-power tests are uniform in $i$, including their version in terms of $u$. Subpower support sizes and exponents eventually satisfy its fixed positive bounds $\delta_i,\kappa_i$. Apply the estimates with $\varepsilon_i$ and then let $i$ grow. The opposite inequalities follow from $|S_n(z)|\le p$, $C_n(z)\ge1/p$, and $\max_v\mu_{2n,z}(v)\ge1/p$.

