# The size of the Mahler measure of randomly signed reciprocal irreducibles

Let $d=2n$. Choose a uniform monic self-reciprocal irreducible polynomial of degree $d$ over $\mathbb F_2$. Lift its endpoints to one and independently give each occupied interior pair a fair common sign, including one sign for an occupied central coefficient. Call the resulting integral polynomial $P$. It is irreducible over $\mathbb Q$. As $d$ tends to infinity through even degrees,

```math
                 \frac{\ln M(P)}{\ln d}\longrightarrow\frac12
                      \qquad\text{in probability}.                 \tag{1}
```

More precisely, for every $v(d)\to\infty$, the probability tends to one that

```math
       \frac{\sqrt d}{v(d)(\ln d)^3}\ \le\ M(P)\ \le\ \sqrt{d+1}.    \tag{2}
```

Write $D_a$ for the maximum number of the first $a$ powers of a root that have distinct binary subset sums. With probability tending to one, simultaneously at every width,

```math
          1-\frac{D_a}{a}\ \ll\ \frac{v(d)(\ln d)^{7/2}}{\sqrt d}.
                                                                        \tag{3}
```

On the same event up to a probability tending to zero, every sparse modular test in the companion theorem has gcd of degree $O(d/\sqrt{\ln d})$. Thus for every fixed $\epsilon>0$, the loss at every width is at most $d^{-1/2+\epsilon}$ with probability tending to one, also on the original prime inputs supplied by that theorem. [Small gcds and transfer to original prime inputs](retaining-powers-when-sparse-tests-at-many-primes-all-have-small-gcd.md) · [Uniform selection at large measure](how-many-original-positions-survive-at-large-mahler-measure.md)

## The support on a growing prefix

Put $A>0$ for a sufficiently large absolute constant chosen below and set

```math
  \Delta=\frac{A(\ln d)^6}{d},\qquad r=e^{-\Delta},\qquad
  k=\lfloor1/\Delta\rfloor .
```

For any prescribed string of $k$ leading interior bits, its count among the binary irreducibles is

```math
        \frac{2^{n-k}}{2n}+O\!\left((k+1)\frac{2^{n/2}}n\right),
```

uniformly in the string. Gao's degree parameter for reciprocal polynomials is $n$ and the allowed prefix length is at most $\lceil n/2\rceil-1$, which includes this $k=o(n)$. Summing over all strings shows that their distribution has total variation distance $O((k+1)2^{k-n/2})$ from the uniform $k$-bit law. The low-end bits equal the leading bits in the same outward order by reciprocity. Consequently at least $k/4$ low-end interior sites through $k$ are occupied except with probability $e^{-\Omega(k)}+O((k+1)2^{k-n/2})$. [Gao, Theorem 2, equations (14) and (16)](https://drops.dagstuhl.de/storage/00lipics/lipics-vol225-aofa2022/LIPIcs.AofA.2022.9/LIPIcs.AofA.2022.9.pdf#page=4)

Write $a_j$ for the integral coefficients and let $F(X)=\sum_{j=0}^{n-1} a_jX^j$. Conditional on the support, set $\sigma^2=\sum_{j<n}a_j^2r^{2j}$. Since $r^k\ge e^{-1}$, on the preceding high-probability event

```math
             \frac{e^{-2}k}{4}\le\sigma^2\le d+1,
             \qquad
             \ln\sigma\ge\tfrac12\ln d-3\ln\ln d-O(1).              \tag{4}
```

In all cases $\sigma\ge1$. All sign estimates below are uniform in the support.

## Logarithmic integrability before the reflected coefficients

Let $m$ denote normalized angular measure. Conditional on the support, the absolute value of $F(re^{it})/\sigma$ has the law of the absolute value of a normalized Rademacher Fourier polynomial. Indeed multiplying $F$ by an independent global fair sign randomizes its deterministic constant. The new sign at zero and all the new occupied nonconstant signs are jointly independent, since this change is a bijection of their sign vectors. The squared Fourier coefficients of the normalized polynomial sum to one. Set $L(t)=\ln(|F(re^{it})|/\sigma)$. The logarithmic integrability theorem gives an absolute $C\ge1$ such that for every $p\ge2$,

```math
               \mathbb E\int |L|^p\,dm\ \le\ (Cp)^{6p}.
```

The expectation here is over the signs, with the support fixed. In particular $`\mathbb E\int |L|\,dm\le (2C)^6`$. [Nazarov, Nishry and Sodin, Corollary 1.2](https://arxiv.org/pdf/1301.0529#page=3)

Put $s=A(\ln d)^6/4$ and $`E=\{t:L(t)<-s\}`$. Take $p=\lceil10\ln d\rceil$, so that $p\le11\ln d$ for large $d$. Fix $A\ge4e(11C)^6$. Markov's inequality gives

```math
               \mathbb E\,m(E)\le((Cp)^6/s)^p\le e^{-p}\le d^{-10}.
```

In particular $m(E)\le d^{-6}$ with probability at least $1-d^{-4}$. Also $`\int|L|\,dm`$ is bounded in probability, uniformly over all supports.

For $t\notin E$, $|F(re^{it})|\ge\sigma e^{-s}\ge e^{-s}$. The omitted coefficients, including their reflected copies, satisfy deterministically

```math
  |P(re^{it})-F(re^{it})|
          \le\frac{r^n}{1-r}\le 2d\exp(-A(\ln d)^6/2)
```

for all large $d$. Hence outside $E$ we have $\ln|P(re^{it})|\ge\ln\sigma+L(t)-o(1)$, uniformly over signs, angles and supports.

## Controlling the exceptional angles

For $r\ge1/2$ and $z=\rho e^{iu}$, perpendicular projection gives $|re^{it}-z|\ge r|\sin(t-u)|$. Thus $\ln^-|re^{it}-z|$ has angular $L^2$ norm at most $`C_0=\ln2+\|\ln|\sin t|\|_2<\infty`$, uniformly over $z$ and $r$. Factoring the monic degree-$`d`$ polynomial and applying the triangle inequality gives

```math
  \big\|\ln^-|P(re^{it})|\big\|_2\le C_0 d,
  \qquad
  \int_E\ln|P(re^{it})|\,dm\ \ge -C_0 d\sqrt{m(E)}.
```

On $m(E)\le d^{-6}$ the latter loss is $O(d^{-2})$. Integrating the estimate on the complement loses at most $`m(E)\ln\sigma+\int |L|\,dm+o(1)`$ relative to $\ln\sigma$. By Jensen's formula the circular integral of $\ln |P|$ at radius one is at least its value at $r$. We obtain

```math
    \ln M(P)\ \ge\ \tfrac12\ln d-3\ln\ln d-O(1)-\int |L|\,dm-o(1)
```

outside an event of probability tending to zero, using (4). The bounded first moment of the integral implies the lower bound in (2) for every $v(d)\to\infty$. Jensen's inequality and Parseval give the deterministic upper bound $M(P)\le(\sum_j a_j^2)^{1/2}\le\sqrt{d+1}$. This proves (1) and (2).

The uniform extraction estimate gives $1-D_a/a\ll\sqrt{\ln M(P)}/M(P)$ for all sufficiently large $M(P)$ and all $a$. Apply (2) with $\min(v(d),\ln d)$, so the guaranteed measure tends to infinity, to obtain (3). No independence is required to intersect this conclusion with the high-probability sparse gcd estimate. The underlying distribution weights binary irreducible supports uniformly and then randomizes their signs. The bounds concern that distribution and leave the exceptional supports and signs open.
