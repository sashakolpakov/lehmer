# Which signs survive a fixed-distance polynomial factor test at higher precision

Select exactly $j$ of $K$ consecutive pairs of powers uniformly. On each selected pair choose one of the three nonempty supports uniformly and assign independent fair signs to its occupied sites. Let $P$ be the resulting signed polynomial and let $M$ be its support, also written as the polynomial with zero-one coefficients on those sites. Fix a monic integral $Q$ of degree $1\le d\le2K$ with $Q(0)=\pm1$, and put $a_Q=\Pr(Q\mid P)$. All the estimates below are uniform in $Q$. In particular they apply to any prescribed reciprocal unit. Write

```math
 v=j/K,\qquad h=\lfloor d/2\rfloor,\qquad e=d-2h,\qquad
 B=\left\lfloor\frac K{\lceil d/2\rceil}\right\rfloor,\qquad s=vB.
```

At every $s\to\infty$ the sign information gives

```math
                   a_Q\le
       \left[\frac{3}{4\pi s}\bigl(1+O(1/s)\bigr)\right]^{d/2}.       \tag{1}
```

If $v\ge v_0>0$, $A=\log(1/a_Q)=o(K)$ and $a_Q>0$, this implies

```math
                 d\le(2+o(1))\,\frac{A}{\log(K/A)}.                   \tag{2}
```

The factor may have repeated or cyclotomic roots. At a frequent-factor prime in the fixed-distance reduction one may substitute $\log(1/((1-\eta)B(x)))$ for $A$ in (2) under the same small-exponent hypothesis. The estimate from parity alone gave an upper bound of order $A$ there. [Fixed-distance law and frequent-factor reduction, (7)–(10)](one-prescribed-even-number-of-nonzero-blocks-detects-full-word-collisions.md)

There is also a conditional statement. Fix **any** parity remainder $z$ modulo $(2,Q)$. When $s/(q^2\log(2d))\to\infty$, for almost every full support mask having that remainder, the independent choices of signs give probability $(1+o(1))q^{-d}$ to *every* one of the $q^d$ residue classes modulo $(2q,Q)$ reducing to $z$. This applies with dyadic $q$ and with $q$ containing several distinct prime factors. The earlier conditional-orientation estimate uses independent fair mask bits before divisibility is imposed. Here the count of active pairs is fixed in advance, and their two support bits have three possible nonempty patterns. [Orientation formula and independent-mask estimate](how-many-sign-orientations-of-a-parity-mask-lift-to-a-reciprocal-factor.md)

## A pair of signs on the character torus

In the power basis of $\mathbb Z[T]/Q$ let $w_i$ represent $T^i$. Each list of $d$ consecutive powers is a unimodular basis since multiplication by $T$ is invertible over the integers. At a character with phase readings $u,w\in\mathbb R/\mathbb Z$ on a pair, the characteristic function of an active pair is

```math
 F(u,w)=\{a+b+ab\}/3,\qquad a=\cos(2\pi u),\quad b=\cos(2\pi w).
```

Given all $K$ pairs, the modulus of the fixed-size average of their products is at most the normalized $`j`$th elementary symmetric sum of the $|F_i|$. The elementary symmetric mean inequality bounds this by $(K^{-1}\sum_i |F_i|)^j\le\exp[-v\sum_i(1-|F_i|)]$. Put $F_1(u)=\max_w|F(u,w)|=\max(1,|1+2\cos(2\pi u)|)/3$, by optimizing the affine function of $b$ over $[-1,1]$.

For an integer $N\ge2$ define $I_{2,N}(s)$ as the mean of $e^{-s(1-|F|)}$ on the $N$-grid in the two-dimensional torus, and $I_{1,N}(s)$ as the mean of $e^{-s(1-F_1)}$ on the one-dimensional grid. Use $N=\infty$ for the Haar integrals. Uniformly in the target and the finite modulus, the probability of any residue modulo $(N,Q)$ is at most

```math
                           I_{2,N}(s)^h I_{1,N}(s)^e.                 \tag{3}
```

The same upper bound for equality over the integers holds with $N=\infty$. Indeed drop the unused pairs after $B$ windows of $\lceil d/2\rceil$ pairs and use $F_1$ on the first site of a final incomplete basis pair. Hölder's inequality with exponent $B$ bounds the integral of the product by the geometric mean of the $B$ single-window moments. In each window the first $d$ phase coordinates are independent uniform coordinates by the power-basis property, over both the finite and continuous tori. This proves (3).

For $r=1,2$ and absolute constants one has $I_{r,N}(s)\le(1/N+C/\sqrt s)^r$. In fact $F\ge-1/3$, and on $F\ge0$ one has $1-F\ge[(1-a)+(1-b)]/3$. Thus $`1-|F|\ge c(\|u\|^2+\|w\|^2)`$ with $`\|\cdot\|`$ the distance to the nearest integer. This also bounds the one-site loss. The Gaussian grid sum is bounded by its zero term plus twice the decreasing Gaussian integral on the positive half-line. In particular a single dyadic modulus $N\asymp\sqrt s$ already gives $a_Q\le(C'/\sqrt s)^d$. Choosing a product of two coprime moduli in the same range gives the identical estimate on their simultaneous divisibility.

For the sharp constant, $|F|$ attains one only at the origin. There $1-|F(u,w)|=(4\pi^2/3)(u^2+w^2)+O((u^2+w^2)^2)$, and $1-F_1(u)$ has the same quadratic coefficient. Consequently $I_{r,\infty}(s)=(3/(4\pi s))^{r/2}(1+O(1/s))$. On a sufficiently small fixed neighborhood the integrated difference from the quadratic Gaussian is bounded by a constant times the integral of $s|y|^4e^{-cs|y|^2}$, and the complement costs $O(e^{-cs})$. This proves (1). If $v\ge v_0$, (3) first gives $d=O_{v_0}(A)$ since each of the two Haar integrals at $v_0$ is strictly less than one. Thus $s\gg_{v_0} K/A$ and tends to infinity when $A=o(K)$. Substitution in (1) proves (2).

## What the actual parity mask leaves to the signs

Write $P=M-2E$, where $E$ is the submask consisting of sites assigned a negative sign. Given $M$, inclusion in $E$ is independent and fair at its occupied sites. Let

```math
 D_q(M)=\max_y\left|q^d\Pr(E\bmod(q,Q)=y\mid M)-1\right|,
 \qquad \Theta=\sum_{a=0}^{q-1}e^{-(s/3)\|a/q\|^2},
 \qquad U(c)=(1+3e^{-cs})^h(1+e^{-cs})^e .
```

For $q\ge2$ and $U(2/3)<2$, every parity remainder satisfies

```math
          \mathbb E[D_q(M)\mid M\bmod(2,Q)=z]
                \le \frac{U(1/3)(\Theta^d-1)}{2-U(2/3)}.             \tag{4}
```

To see the joint estimate, for $u\in(\mathbb Z/q)^d$ let $G_M(u)$ be the product over occupied sites of $|\cos(\pi u\cdot w_i/q)|$. Fourier inversion gives $D_q(M)\le\sum_{u\ne0}G_M(u)$. To average this on a specified parity class, expand its indicator in the characters $\lambda\in(\mathbb F_2)^d$. Fix $u,\lambda$. On an active pair let $C_i=|\cos(\pi u\cdot w_i/q)|$ and $\sigma_i=(-1)^{\lambda\cdot w_i}$ for its two sites. The expected product of the parity character and the cosine factors on this pair is

```math
             V=(\sigma_1 C_1+\sigma_2 C_2+
                              \sigma_1\sigma_2 C_1 C_2)/3 .
```

If at least one $\sigma_i=-1$, the modulus is at most $1/3$, by checking the four corners of the square $[0,1]^2$ for this bilinear expression. If both signs are positive then $1-V\ge[(1-C_1)+(1-C_2)]/3$. In both cases, writing $\theta_i=u\cdot w_i/q$,

```math
       1-|V|\ \ge\ \tfrac13\bigl(\mathbf1_{\lambda\text{ detects the pair}}
                                        +\|\theta_1\|^2+\|\theta_2\|^2\bigr).
```

Apply the fixed-size symmetric mean inequality to these $|V|$ and exponentiate as in (3). The resulting upper bound factors into one function of $\lambda$ and one of $u$. Summing the first function over all $\lambda$ costs at most $U(1/3)$ by the same window Hölder bound, since each complete pair in a binary basis has three detected states and one undetected state. A last unpaired bit has one state of each kind. Summing the second function over $u\ne0$ costs at most $\Theta^d-1$. To obtain the subtraction, apply Hölder on the nonzero vectors only; each window's basis change preserves this set and removes exactly the unit contribution at the zero vector. This proves

```math
       \mathbb E[\mathbf1_{M\bmod(2,Q)=z}D_q(M)]
                             \le2^{-d}U(1/3)(\Theta^d-1).
```

For the unweighted parity probability a detected pair has active average $-1/3$. The symmetric mean bound therefore gives loss at least $2/3$ per detected pair in the exponent times $v$. Summing over nonzero $\lambda$ gives $|2^d\Pr(M\bmod(2,Q)=z)-1|\le U(2/3)-1$. Dividing yields (4), without a factor exponential in $d$ from conditioning. The estimate $\Theta-1\le2e^{-s/(3q^2)}/(1-e^{-s/(3q^2)})$ proves the stated conditional equidistribution by Markov's inequality. For each mask, $y\mapsto M-2y$ bijects residue vectors modulo $q$ with the lifts of its parity remainder modulo $2q$.

## The constant for an irreducible reciprocal example

Fix $d=2^a$ with $a\ge1$ and take $Q=T^d+1=\Phi_{2d}$. Let $K$ range over multiples of $h=d/2$ and $j/K$ approach a positive constant. The ring separates the pairs into $h$ independent coordinate planes once their activation counts $N_i$ are given. In each plane an active step has characteristic function $F$. A simultaneous change of sign in a pair of powers preserves this law. The $N_i$ have hypergeometric marginals of mean $\mu=j/h=s$.

For this fixed $h$ the probability that some $|N_i-\mu|>\mu^{2/3}$ is $O_h(e^{-c\mu^{1/3}})$. Indeed the symmetric mean bound gives $\mathbb E e^{uN_i}\le(1+(e^u-1)/h)^j\le e^{\mu(e^u-1)}$ for either sign of $u$; use $|u|$ a small multiple of $\mu^{-1/3}$. Given $N_i=l\to\infty$, the return probability in that plane is $\int F^l=(3/(4\pi l))(1+O(1/l))$. The same quadratic expansion as above applies to $-\log F$ near zero, and outside a small neighborhood the modulus is bounded below one. Multiplication over the planes and the tail estimate give

```math
                       a_Q\sim (3/(4\pi s))^{d/2}.
```

Thus the leading constant in (1) occurs at each of these fixed degrees for an irreducible reciprocal polynomial. The calibration is cyclotomic. The bounds above leave open a uniform exponential decay in $K$ for the nontorsion factors capable of supporting the marked finite-prime return.
