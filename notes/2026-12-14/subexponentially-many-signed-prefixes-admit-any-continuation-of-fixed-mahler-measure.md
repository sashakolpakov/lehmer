# How many signed prefixes have a continuation of bounded Mahler measure?

Fix $T\ge1$. The number of length-$`k`$ coefficient prefixes $(a_1,\ldots,a_k)$ after the fixed constant term of constant-one signed integer polynomials $F$ satisfying $M(F)\le T$ is at most

```math
                         \exp\!\big(O_T(k/\ln(2k))\big).           \tag{1}
```

The degree and the subsequent coefficients are unrestricted within the signed alphabet. Zeros after the end of a polynomial are allowed in its prefix. In particular, among the $2^k$ absolute support masks, the proportion admitting even one such signing and continuation is at most $2^{-k}\exp(O_T(k/\ln(2k)))$. Therefore for each fixed $\epsilon>0$, outside a proportion at most $2^{-k}\exp(O_\epsilon(k/\ln(2k)))$, **every** signed continuation that is a marked irreducible retains at least $(1-\epsilon)a$ original positions at **every** width $a$. The conclusion also applies when the signed host has a marked factor with cyclotomic cofactor. Choose $T=T(\epsilon)$ in the all-width selection theorem. [Uniform selection at large measure](how-many-original-positions-survive-at-large-mahler-measure.md) · [Finite prefix certificates and nonsigned factors](which-coefficient-prefixes-can-extend-to-a-signed-polynomial-of-small-mahler-measure.md)

The fixed-degree count uses the nonzero discriminant to bound the energy of all the folded zeros. The proof below uses the signed coefficient budget on one circle and Fejér averaging, so the ambient degree does not enter. [Fixed-degree count and grouped exterior-factor approximation](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Sampling the logarithm on a circle

Take $k$ sufficiently large. Put $t=\lfloor (\ln k)/16\rfloor$ and choose an integer $L\in[t,2t)$ as below. Set $r=e^{-L/k}$, $\rho=e^{-1/k}$ and $W(z)=F(rz)$. For all zeros $\gamma$ of $W$ strictly inside the disk form the normalized Blaschke product

```math
               A(z)=\prod_{|\gamma|<1}\frac{1-z/\gamma}{1-\bar\gamma z}.
```

Here $A(0)=1$, all coefficients are real, and $`\|A\|_\infty\le T`$ on the disk by Jensen's formula for $F$. Write $G=W/A$, which is a polynomial with no zeros in the open disk. Define $U=zW'/W$, $B=zG'/G$, and $u(\theta)=\ln|F(re^{i\theta})|$. With $m$ normalized angular measure,

```math
       U=B+zA'/A,\qquad B_j=[z^j]B=2j\int u(\theta)\cos(j\theta)\,dm
                   \quad(j\ge1).                                   \tag{2}
```

Indeed $\ln |A|$ is constant on the unit circle and the Fourier expansion of each logarithmic root factor of $G$ gives (2), including boundary zeros by integrability. Jensen's formula gives $`\int u\,dm\ge0`$. From $2u^+\le\ln(1+|W|^2)$ and Parseval,

```math
      \int|u|\,dm\le \ln\!\left(1+\sum_j |[X^j]F|^2r^{2j}\right)
                  \le \ln\!\left(1+(1-r^2)^{-1}\right)\ll\ln k.    \tag{3}
```

If two integer prefixes agree through position $j-1$ and differ at $j$, their $U$ coefficients first differ at $j$ by at least $jr^j$. This follows from $[z^j]\log W=r^j([X^j]F+[X^j]\log(1+\sum_{i<j,\ i\ge1}a_iX^i))$.

For fixed $0<\eta<1$, the grouped Blaschke approximation gives joint classes of the choice $L$ and the function $A$ with logarithmic count $O_{T,\eta}(k/\ln k)$ and within-class supremum distance at most $\eta$ on $|z|=\rho$. To check that this applies with arbitrary degree, use the exterior list $1/\beta$ where $\beta$ ranges over zeros of $F$ inside the unit circle. The sum of its positive log radii is at most $\ln T$. In the grouped construction substitute $k$ for the angular resolution parameter and take $v=r/\beta$ wherever $|v|>1$. These are exactly the factors above, with $\gamma=1/v$. The proof uses the depth bound to obtain at most $k\ln T/t$ eligible roots, chooses $L$ from the indicated $t$ consecutive integers, and estimates the sample costs for groups of depths $k\ln(1/|\beta|)-L$. No other roots or bound on the total number of roots enter those class counts. The later discriminant and trace estimates of the fixed-degree result are replaced below. [Grouped approximation, including the adaptive choice of radius](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md#choose-the-folding-radius-and-the-groups-together)

## An amplified filter and a Fejér mean

Choose one actual representative $A_0$ per class. For an integer $s\ge1$, set

```math
       E=A_0^s-(A_0-A)^s=A J,\qquad
       J=\sum_{v=0}^{s-1}A_0^{s-1-v}(A_0-A)^v,\qquad V=EU.
```

Thus $E(0)=1$ and $V=EB+JzA'$ is analytic in the disk. Fix $C_T\ge2$ sufficiently large that all of $`\|E\|_\infty,\|J\|_\infty,\|A_0^s J\|_\infty,\|A_0^{2s}\|_\infty`$ are bounded by $C_T^s$. Enlarge it for the fixed factors from the estimates below. Put $s=\lceil\ln k/(64\ln C_T)\rceil$ and choose the fixed class precision $\eta\le C_T^{-400}$. Then $C_T^s\ll_T k^{1/64}$ and $(C_T\eta)^s\le k^{-6}$.

On $|z|=\rho$, (2) and (3) imply $|B(z)|\ll k^2\ln k$. Cauchy's estimate gives $|A'(z)|\ll Tk$. Also $`\|E-A_0^s\|_\rho\le\eta^s`$. Consequently

```math
   A_0^sV=A_0^{2s}B+D+\mathcal E,\qquad D=A_0^s J zA',
       \qquad \|\mathcal E\|_\rho\ll_T k^{-6}k^2\ln k.              \tag{4}
```

The first term of (4) is sampled directly. Let $c_l=[z^l]A_0^{2s}$. For $1\le j\le k$,

```math
   \frac{[z^j]A_0^{2s}B}{j}
     =2\int u(\theta)\Re\!\left[e^{-ij\theta}
          \sum_{l=0}^{j-1}(1-l/j)c_l e^{il\theta}\right]dm .        \tag{5}
```

The sum in brackets after the exponential is the Fejér mean of $A_0^{2s}$. Its supremum is at most $C_T^s$ because the Fejér kernel is positive of mass one. Thus one common signed empirical measure approximates all $k$ coordinates in (5) to within $k^{-1/8}/100$, at log recording cost

```math
                    O_T\!\left(k^{1/4}C_T^{2s}\ln^4 k\right).      \tag{6}
```

Indeed the signed measure $`2u\,dm`$ of total variation $O(\ln k)$ is an average of atoms with weights $\pm C\ln k$ or zero for an absolute $C$. Sample $O(k^{1/4}C_T^{2s}\ln^3 k)$ atoms. Hoeffding's inequality and a union bound give simultaneous error below $k^{-1/8}/200$ for some sample. Angles may be rounded to a grid of mesh at most $k^{-4}$ for large $k$: each feature has derivative bounded by $O(k^2 C_T^s)$ by its Fourier coefficients. The grid contributes $O(\ln k)$ nats per sample.

For the second term in (4), Parseval gives $\sum_{j\le k}|[z^j]zA'|^2/j\le k T^2$. Multiplication by a bounded analytic function increases this weighted squared norm by at most the square of its supremum. In fact each unweighted prefix has this property by Parseval applied after truncating the input, and summation by parts gives the decreasing weights $1/j$ for series with zero constant. Hence

```math
                  \sum_{j\le k}|[z^j]D|^2/j\ll_T C_T^{2s}k .
```

Round $[z^j]D$ to the nearest multiple of $jk^{-1/8}/32$. The resulting integers $z_j$ satisfy $\sum_{j\le k}j|z_j|\le\sum jz_j^2\ll_T C_T^{2s}k^{5/4}$, using $`|\mathop{\mathrm{round}}(x)|\le2|x|`$ for nonzero rounded integers. The log count of integer vectors with $\sum j|z_j|\le Y$ is $O(\sqrt{1+Y})$: their exponential generating bound is $e^{bY}\prod_{j\ge1}(1-e^{-bj})^{-2}$, with $b=(1+Y)^{-1/2}$. This costs $O_T(C_T^s k^{5/8})$. Both this and (6) are $O_T(k^{2/3})$.

## Uniqueness and consequence for signed supports

If two polynomials have all the same records, (4)–(6) bound the difference of their $`j`$th coefficients of $A_0^sV$ by $jr^j/4$ for every $j\le k$ and large $k$. Indeed $r^j\ge k^{-1/8}$, and extracting a coefficient through $k$ on $|z|=\rho$ costs at most $e$. Suppose their prefixes first differ at $j$. The $`j`$th coefficient of $E_1E_2(U_1-U_2)$ then has magnitude at least $jr^j$ since $E_1(0)=E_2(0)=1$. This series equals $E_2V_1-E_1V_2$. Its difference from $A_0^s(V_1-V_2)$ has supremum at most $O_T((C_T\eta)^s k^2\ln k)$ on the sampled circle, using $V_i=E_iB_i+J_i zA_i'$. Its $`j`$th coefficient is therefore $o(k^{-1/8})$, a contradiction. This proves (1).

For a uniform binary reciprocal irreducible of degree $2n$, set $k=n$. There are $(1+o(1))2^n/(2n)$ such supports. At most $\exp(O_T(n/\ln n))$ admit even one signed continuation of measure at most $T$. Thus for each fixed $\epsilon>0$, with probability at least $1-2^{-n}\exp(O_\epsilon(n/\ln n))$ all its signings have the $(1-\epsilon)a$ selection at all widths. This assertion also follows for fixed full degree from the earlier polynomial count alone. The prefix result gives the additional guarantee for continuations of unrestricted degree. [Random-sign comparison and finite-field transfer](the-size-of-the-mahler-measure-of-randomly-signed-reciprocal-irreducibles.md)

The same full-polynomial count strengthens the unrestricted-mask factor sieve. For every fixed $T$ the number of monic integral irreducibles of degree $j$ and measure at most $T$ is $\exp(O_T(j/\ln(2j)))$. Each one's reduction divides at most a fraction $2^{1-j}$ of the monic constant-one binary masks of degree $D\ge j$, including $D=j$. Only constant-one reductions need be considered for a factor of a signed unit polynomial. Summing the geometric tail over $j\ge m$ gives an exceptional probability at most $\exp(-m\ln2+O_T(m/\ln(2m)))$, uniformly in $D$. Every fixed $T$ is therefore permitted in the positive-density finite sieve for avoiding small factors across all degrees. These abundance statements leave individual exceptional masks open. [Finite sieve and cofactor conditions](which-coefficient-prefixes-can-extend-to-a-signed-polynomial-of-small-mahler-measure.md#all-sufficiently-large-factors-of-an-unrestricted-binary-mask)
