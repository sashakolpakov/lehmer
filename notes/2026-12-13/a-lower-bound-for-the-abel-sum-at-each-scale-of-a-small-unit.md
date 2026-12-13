# A lower bound for the Abel sum at each scale of a small unit

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$ whose distinct conjugates have nontorsion quotients. Thus positive powers preserve its degree. Every Salem number satisfies this condition. Write $`H=\ln M(\alpha)>0`$, take $`L\ge d`$, and let $`V_\alpha(L)\ge1`$ denote the angular energy in [the binary growth inequality, formula (1)](an-abel-sum-for-the-binary-growth-of-conjugate-powers-at-one-exact-order.md). With an absolute constant,

```math
      H+\frac dL\ \gg
      \ \left(\frac{\ln(2+V_\alpha(L))}{V_\alpha(L)}\right)^3.             \tag{1}
```

This is unconditional for each finite $`L`$. For a Salem number with $`H=\ln\alpha`$, let $`S_m`$ be the sum of the $`m`$th powers of all its unit-circle conjugates. At **every** scale $`L=dt`$ with $`t`$ sufficiently large and $`t\le1/H`$,

```math
     \sum_{m\ge1}\frac{e^{-2m/(dt)}}{m}|S_m|^2
                          \gg d\,t^{1/3}\ln t .                         \tag{2}
```

In particular this gives $`\gg dH^{-1/3}\ln(1/H)`$ at $`t=1/H`$ along a sequence with $`H\to0`$. The exact-order counting argument gives the stronger **conditional** target $`\gg_{K,B}d/H`$ at that scale, assuming the proposed $`B\ln p`$ bound and GRH for the simultaneous residual-index theorem. [Conditional estimate, formula (10)](an-abel-sum-for-the-binary-growth-of-conjugate-powers-at-one-exact-order.md#what-the-count-implies-for-a-salem-number)

For every signature the same lower bound holds for the ordinary conjugate phases, and for every fixed $`0<\beta<1/3`$ it is already visible in frequencies $`m\le\lceil d/t^\beta\rceil`$. There is also a degree-independent geometric consequence. If $`D`$ denotes the centered counting discrepancy of the conjugate angles in turns, then $`\|D\|_2\gg H^{-1/3}`$ when $`H`$ is small. [Finite-frequency estimate](#how-many-initial-frequencies-suffice) · [Angular discrepancy](#a-count-of-conjugate-angles-in-arcs)

The proof uses the resultant divisibility in Dobrowolski's method and the discriminant normalization in Matveev's refinement. We keep the Vandermonde divisor as a polynomial until averaging over circles. This places the cutoff $`e^{-1/L}`$ inside the estimate, even when two conjugates are very close. [Dobrowolski on Mahler measure](https://doi.org/10.4064/aa-34-4-391-401) · [Matveev on the discriminant](https://www.mathnet.ru/eng/mzm1729)

## A polynomial carrying the prime divisibilities

Use variables $`w_1,\ldots,w_d`$ and write $`\mathcal V(w)=\prod_{i<j}(w_j-w_i)`$. Fix integers $`k\ge1`$, $`P\ge2`$. Take a confluent Vandermonde matrix on $`w_i`$ with multiplicity $`k`$ and on $`w_i^q`$ with multiplicity one for every prime $`q\le P`$. Write $`s=\pi(P)`$, $`B=k+s`$ and $`N=dB`$. The columns are the monomials of degrees $`0`$ through $`N-1`$. The rows of derivative order $`j`$ are divided by $`j!`$, so their entries at $`w_i`$ are $`\binom{\ell}{j}w_i^{\ell-j}`$ for $`\ell\ge j`$, zero otherwise. Denote the determinant by $`D(w)`$. Its product formula follows from ordinary Vandermonde by taking coalescing variables and Taylor expanding the rows. Up to sign the quotient

```math
                       F(w)=D(w)/\mathcal V(w)^{k^2+s}
```

is an integer polynomial. Indeed its factors are the quotients $`\mathcal V(w^q)/\mathcal V(w)`$, all the products $`\prod_{i,j}(w_i^q-w_j)^k`$, and the products $`\prod_{i,j}(w_i^{q'}-w_j^q)`$ for distinct primes $`q<q'`$. Each Vandermonde quotient equals the product of the integer polynomials $`(w_j^q-w_i^q)/(w_j-w_i)`$. Each listed factor is invariant under permutations of the $`w_i`$.

At the conjugates $`z=(z_1,\ldots,z_d)`$ all factors are nonzero rational integers. Within a powered list this uses the condition on quotients of conjugates. Across two different power lists there can be no common value, since absolute logarithmic Weil height scales by the power and is positive at $`\alpha`$. Let $`P_\alpha`$ be the minimal polynomial. For a prime $`q`$ one has $`P_\alpha(\alpha^q)\in q\mathbb Z[\alpha]`$ by the Frobenius congruence. Its norm is the cross product with the ordinary list up to sign, so the norm is divisible by $`q^d`$. Writing $`\vartheta(P)=\sum_{q\le P}\ln q`$ over primes gives

```math
                         \ln |F(z)|\ge dk\,\vartheta(P).                 \tag{3}
```

## Averaging the quotient on enlarged circles

Write $`z_i=e^{u_i+\mathrm i\theta_i}`$ and $`r=e^{-1/L}`$. On each circle of radius $`e^{u_i}/r`$ take an independent point $`W_i`$ distributed by harmonic measure at $`z_i`$. The log submean inequality gives $`\ln|F(z)|\le\mathbb E\ln|F(W)|`$. Coincidence sets on the torus have measure zero. All the logarithms in the following factorization are integrable, by the logarithmic singularity of the linear differences after the one-variable angular powers. With $`V=V_\alpha(L)`$, the finite pair formula for the Abel sum gives

```math
 \mathbb E\ln|\mathcal V(W)|\ge\frac d2\ln d-d(V-1).
```

In fact enlarging all the radii adds $`\binom d2/L`$ to the sum of pair averages in that formula. Also $`\sum_i\ln^+|W_i|\le H+d/L=H'`$. [Poisson calculation for a pair of conjugates, formula (4)](an-abel-sum-for-the-binary-growth-of-conjugate-powers-at-one-exact-order.md#the-logarithmic-integral-for-an-integer-minor)

Bound each row norm of $`D`$ by Hadamard's inequality, using $`\binom{\ell}{j}\le(eN/j)^j`$ at $`j\ge1`$. An ordinary row at $`w_i^q`$ costs at most $`\sqrt N\max(1,|w_i|)^{qN}`$. For a derivative row at $`w_i`$ the bound is $`\sqrt N(eN/j)^j\max(1,|w_i|)^N`$, with the binomial factor replaced by one at $`j=0`$. Consequently

```math
 \ln|D(W)|\le \frac N2\ln N
       +d\sum_{j=1}^{k-1}j\ln(eN/j)
       +N\left(k+\sum_{q\le P}q\right)H'.
```

Subtract the lower bound for the expected denominator and divide by $`d`$. The coefficient of $`\ln d`$ on the right is zero because $`B+k(k-1)=k^2+s`$. Applying (3) gives the **finite inequality**

```math
  k\vartheta(P)\le \frac B2\ln B+\sum_{j=1}^{k-1}j\ln(eB/j)
        +(k^2+s)(V-1)+B\left(k+\sum_{q\le P}q\right)H'.                 \tag{4}
```

No degree-dependent factor is hidden in (4).

## Choosing the primes and multiplicity

Put $`v=\max(v_0,V)`$ with a sufficiently large absolute $`v_0`$. Choose large absolute constants $`C_1,C_2`$ and let $`k=\lceil C_1v/\ln v\rceil`$ and $`P=\lceil C_2 k v\rceil`$. The Chebyshev estimates give $`\vartheta(P)\ge cP`$, $`s\ll P/\ln P`$ and $`\sum_{q\le P}q\ll P^2/\ln P`$. First choose $`C_2`$ sufficiently large to make $`k^2 v/(kP)`$ small. Then choose $`C_1`$ sufficiently large to make $`sv/(kP)\ll v/(k\ln P)`$ small. With these two constants fixed, $`B\asymp P/\ln P`$. The ratios to $`kP`$ of $`B\ln B`$ and of the derivative sum in (4) tend to zero as $`v\to\infty`$. Indeed the first is $`O(1/k)`$, and the second is at most $`O(k^2\ln(eB)/(kP))=O(\ln v/v)`$. Enlarge $`v_0`$ to ensure these terms and the rank term together cost at most $`ckP/2`$.

The last term in (4) is therefore at least $`ckP/2`$. Its coefficient is $`O(P^3/(\ln P)^2)`$. Substitution gives

```math
                 H'\gg\frac{k(\ln P)^2}{P^2}
                      \gg\left(\frac{\ln v}{v}\right)^3 .
```

The use of a fixed floor $`v_0`$ only changes the absolute constant in (1), since $`V\ge1`$.

For $`L=dt`$, $`H\le 1/t`$ implies $`H'\le2/t`$. Inverting (1) gives $`V_\alpha(dt)\gg t^{1/3}\ln t`$ for large $`t`$, since the initial bound $`V\gg t^{1/3}`$ already forces $`\ln(2+V)\gg\ln t`$. At a Salem number the radial pair term is nonnegative, $`d(1-r^2)\le2/t`$, and

```math
 T_m=|S_m|^2+4e^{-mH}\mathop{\mathrm{Re}}S_m+2+2e^{-2mH}
          \le 2|S_m|^2+8 .
```

Thus $`V\le C+d^{-1}\sum_m r^{2m}|S_m|^2/m+O(d^{-1}\ln(2+dt))`$. The last error is $`O(1+\ln t)`$ uniformly for $`d\ge2`$ and is absorbed by $`t^{1/3}\ln t`$ at large $`t`$. This proves (2). It also gives the same lower bound for the unweighted harmonic sum through $`\lceil dt\ln(2d)\rceil`$. Indeed $`|S_m|\le d`$ and the contribution beyond that cutoff to the Abel sum is $`O(1)`$ by the exponential tail integral. Equation (2) gives no degree-independent positive lower bound for $`H`$.

## An angular count for every signature

Write $`d\mu(s)=ds/(\pi(1+s^2))`$. For each frequency the Fourier transform of this Cauchy density gives

```math
 T_m=\int_{\mathbb R}
   \left|\sum_{i=1}^d e^{\mathrm im(\theta_i+s u_i)}\right|^2 d\mu(s).
```

Indeed expanding the square integrates each cross term against $`\int e^{\mathrm i xs}d\mu(s)=e^{-|x|}`$. The same probability measure works at every frequency. Define $`E_*(L)=\sum_{m\ge1}e^{-2m/L}T_m/m`$. Since $`\sum_i u_i=0`$, the sum of the pairwise radial maxima is nonnegative by $`\max(u_i,u_j)\ge(u_i+u_j)/2`$. For $`L=dt`$ with $`t\ge2`$ one also has $`d(1-e^{-2/L})\le1`$. Formula (1) of the binary growth note therefore gives $`V_\alpha(dt)\le1+E_*(dt)/(2d)`$. The lower bound proved above implies

```math
                 E_*(dt)\gg d\,t^{1/3}\ln t
                        \qquad(t_0\le t\le1/H).                         \tag{5}
```

This holds for every unit satisfying the power-degree hypothesis. Every positive log Mahler measure of an algebraic unit has such a representative. To see this, take a positive integer $`b`$ killing all root-of-unity quotients among conjugates of the original unit $`\beta`$. All positive powers of $`\beta^b`$ generate $`F=\mathbb Q(\beta^b)`$, since distinct conjugates of $`\beta^b`$ have distinct positive powers. Put $`e=[\mathbb Q(\beta):F]`$ and $`\alpha=N_{\mathbb Q(\beta)/F}\beta`$. Then $`\alpha^b=\beta^{be}`$, whence $`\mathbb Q(\alpha^j)=F`$ for every positive $`j`$. The Weil height satisfies $`h(\alpha)=e h(\beta)`$, giving $`[F:\mathbb Q] h(\alpha)=\ln M(\beta)`$. Formula (5) applies to the conjugates of this representative. [Passage to a power-stable field](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

In fact the same lower bound holds directly for the conjugate angles $`\theta_i`$, for every signature. Write $`\rho=e^{-2/L}`$ and $`E_0(L)=\sum_{m\ge1}\rho^m|\sum_i e^{\mathrm im\theta_i}|^2/m`$. For $`a\ge0`$ and $`|z|=1`$ one has

```math
 |e^{a/2}-\rho e^{-a/2}z|^2-|1-\rho z|^2
                  =(e^a-1)(1-\rho^2e^{-a})\ge0.
```

Use $`a=|u_i-u_j|`$ and $`z=e^{\mathrm i(\theta_i-\theta_j)}`$. Thus the pair logarithm $`\max(u_i,u_j)+\ln|1-\rho e^{-a}z|`$ is at least $`(u_i+u_j)/2+\ln|1-\rho z|`$. Summing the first term over pairs gives zero because the norm of a unit has absolute value one. The angular expansion of the second term in the pair formula now gives

```math
 V_\alpha(L)\le1+
 \left[\tfrac12\ln\!\big(d(1-\rho)\big)+E_0(L)/(2d)\right]_+.
```

Consequently for $`L=dt`$ as in (5) the ordinary angular phases alone satisfy

```math
                         E_0(dt)\gg d\,t^{1/3}\ln t .                    \tag{6}
```

## How many initial frequencies suffice

Let $`a_m=|\sum_i e^{\mathrm im\phi_i}|^2`$ for any collection of at most $`d`$ angles, or take an average of these quantities over collections. Thus $`a_{-m}=a_m\ge0`$, $`a_0\le d^2`$, and $`a_m`$ is the Fourier transform of a positive measure on angle differences. For each integer $`J\ge2`$ and integer $`h`$,

```math
 \sum_{\ell=-J}^{J}(1-|\ell|/J)a_{h+\ell}
       \le a_0+2\sum_{1\le m\le J}a_m .
```

Indeed the left side is the integral of $`e^{\mathrm ihx}F_J(x)`$ against that difference measure, where $`F_J(x)=J^{-1}|\sum_{j=0}^{J-1}e^{\mathrm ijx}|^2\ge0`$. Its absolute value is at most the same integral with $`h=0`$. Every interval of $`J`$ consecutive integers can be centered at an integer $`h`$ so that all its weights are at least one half. Write $`B_J=\sum_{m=1}^Ja_m`$ and $`U_J=\sum_{m=1}^J a_m/m`$. On a block $`kJ<m\le(k+1)J`$, $`k\ge1`$, bound the weight $`e^{-2m/L}/m`$ by $`e^{-2kJ/L}/(kJ)`$. Summing the blocks gives

```math
 \sum_{m\ge1}\frac{e^{-2m/L}}m a_m
 \le U_J+\left(2d^2/J+4B_J/J\right)
              \ln\!\left(\frac{1}{1-e^{-2J/L}}\right).                  \tag{7}
```

Let $`a_m=|\sum_i e^{\mathrm im\theta_i}|^2`$, $`T_m`$, or, for a Salem number, $`|S_m|^2`$. At $`L=dt`$ the Abel sum on the left of (7) is at least $`cA\ln t`$, where $`A=d\,t^{1/3}`$, by (6), (5) or (2) respectively. Take $`J_0=\max(2,\lceil C_0 d/t^{1/3}\rceil)`$ with a sufficiently large absolute $`C_0`$. At every $`J\ge J_0`$ the logarithm on the right is at most $`\ln(1+L/(2J))\le2\ln t`$ for sufficiently large $`t`$. Also $`d^2/J\le A/C_0`$. For any $`M\ge J_0`$, either $`U_M\ge c A\ln t/2`$, or application of (7) at every $`J_0\le J\le M`$ forces $`B_J/J\ge c' A`$. In the second case partial summation gives

```math
 U_M=\frac{B_M}{M}+\sum_{j=1}^{M-1}\frac{B_j}{j(j+1)}
          \gg A\bigl(1+\ln(M/J_0)\bigr).
```

In particular the first $`J_0`$ frequencies already carry $`\gg d\,t^{1/3}`$. Now fix any $`0<\beta<1/3`$ and take $`M=\lceil d/t^\beta\rceil`$. The discriminant upper bound (5) in the binary growth note gives $`V_\alpha(dt)\le 2+(\ln d)/2`$ because the discriminant is a nonzero integer. Combined with (1) this gives $`\ln d\gg t^{1/3}\ln t`$ for large $`t`$. In particular $`d/t^{1/3}\to\infty`$, and $`\ln(M/J_0)=(1/3-\beta)\ln t+O(1)`$. Both cases therefore give the full lower bound. At $`t=1/H`$ this proves

```math
 \sum_{m=1}^{\lceil dH^\beta\rceil}
       \frac1m\left|\sum_{i=1}^d e^{\mathrm im\theta_i}\right|^2
            \gg_\beta d H^{-1/3}\ln(1/H)
           \qquad (0<\beta<1/3,\ H\ \hbox{sufficiently small}).           \tag{8}
```

For a Salem number (8) also holds when the inner sum runs only over its unit-circle conjugates. The cutoff is $`o(d)`$ along any sequence with $`H\to0`$. Equation (8) is a necessary condition for such a sequence. The complementary upper bound that would exclude it remains open.

The endpoint loss has an example among angular point sets. Take a regular $`q`$-gon with $`s`$ points at each vertex, $`d=qs`$ and $`t=s^3`$. The squared power sum is $`d^2`$ on multiples of $`q`$ and zero elsewhere. The full Abel sum is $`(d^2/q)\ln(1/(1-e^{-2q/(dt)}))\asymp d\,t^{1/3}\ln t`$. Through $`Cq`$ it equals $`d\,t^{1/3}\sum_{j\le C}1/j`$. For fixed $`C\ge1`$ this attains the order of the endpoint estimate. This example concerns the Fejér argument for positive point sets.

## A count of conjugate angles in arcs

Use angles in turns, $`x_i=\theta_i/(2\pi)\pmod 1`$, and define $`D(x)`$ by subtracting the mean from $`\#\{i:0\le x_i<x\}-dx`$ on $`[0,1)`$. For $`m\ne0`$ its Fourier coefficients have modulus $`|\sum_i e^{\mathrm im\theta_i}|/(2\pi |m|)`$, by distributional differentiation on the circle. At $`J_0=\max(2,\lceil C_0 d/t^{1/3}\rceil)`$ the endpoint estimate gives

```math
 \sum_{m=1}^{J_0}\frac1{m^2}\left|\sum_i e^{\mathrm im\theta_i}\right|^2
     \ge U_{J_0}/J_0\gg t^{2/3}.
```

At $`t=1/H`$, Parseval's identity therefore gives the absolute bound

```math
                     \|D\|_{L^2([0,1])}\gg H^{-1/3}.                     \tag{9}
```

Equivalently, for two independent uniform endpoints $`x,y`$, the root-mean-square error in the number of conjugates in the oriented arc from $`x`$ to $`y`$ is at least $`cH^{-1/3}`$. Indeed its counting error is $`D(y)-D(x)`$ and has second moment $`2\|D\|_2^2`$. For a fixed length $`v`$, the translation-mean square $`\int_0^1 |D(x+v)-D(x)|^2\,dx`$ is at most $`4\|D\|_2^2`$. Its mean over lengths is $`2\|D\|_2^2`$, so at least one third of all lengths have translation-mean square at least $`\|D\|_2^2`$. This uses all the conjugate phases of the power-stable representative. For a Salem number it holds also for the $`d-2`$ unit-circle conjugates, using those points and their own mean density.

Even irreducible cyclotomic polynomials with equidistributed conjugates illustrate the limit of an upper bound based only on angular equidistribution and integer traces. For squarefree odd $`n`$, take the primitive $`n`$th roots. Their power sum is the Ramanujan sum $`c_n(m)`$. The product formula $`c_n(m)=\prod_{\ell\mid n}(\ell\mathbf 1_{\ell\mid m}-1)`$ follows from the Chinese remainder theorem. Expanding its square and summing over multiples gives

```math
 \|D\|_2^2=\frac1{2\pi^2}\sum_{m\ge1}\frac{|c_n(m)|^2}{m^2}
           =\frac1{12}\prod_{\ell\mid n}2(1-1/\ell).
```

This tends to infinity when $`n`$ runs over products of the first odd primes. Each fixed nonzero normalized Fourier coefficient tends to zero, since $`|c_n(m)|`$ is bounded in terms of $`m`$ and $`\varphi(n)\to\infty`$. These polynomials have torsion roots. Ruling out (9) for nontorsion units of small positive measure requires an additional restriction on their conjugates.
