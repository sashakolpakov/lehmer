# Counting small nonsplit trace supports at every prime

Fix $`C>0`$ and let $`n=\lceil C\log p\rceil`$ for an odd prime $`p`$. For each $`z\in\mathbb F_p`$ with $`z^2-4`$ a nonsquare, take a root $`x`$ of $`X^2-zX+1`$ in $`\mathbb F_{p^2}`$ and set
```math
 T_n(z)=\left\{\sum_{j=1}^n e_j(x^j+x^{-j}):e_j\in\{0,1\}\right\}.
```
Both choices of root give the same set. Let $`B_p(C,\delta)`$ count the parameters with $`\mathop{\mathrm{ord}}(x)\ge(\log_2(p^2))^2`$ and $`|T_n(z)|\le p^\delta`$. There is an absolute constant $`K_0`$ such that for each fixed $`C>0`$ and all sufficiently small fixed $`u=\delta/C>0`$,
```math
 \limsup_{p\to\infty}\frac{\log(1+B_p(C,\delta))}{\log p}
 \le\frac{\delta^2}{4C(\log(C/\delta)-K_0)}.                 \tag{1}
```
The limit runs over all odd primes. The allowed upper bound on $`u`$ may depend on $`C`$. The estimate includes every archimedean signature of the reciprocal algebraic labels used in the proof. Two adjacent scalar traces reconstruct an ordinary sum at the cost of squaring the support bound. Working directly with the trace support improves the resulting leading upper exponent by a factor of two. A logarithmic upper count on a density-one set would suffice for Lehmer's conjecture. [Nonsplit trace criterion](testing-lehmer-on-the-nonsplit-norm-one-tori.md) · [Long-period parameter count](many-long-period-parameters-in-the-nonsplit-trace-test.md)

## Retaining the scalar support in characteristic zero

Write $`S_j(y)`$ for the binary sums of $`1,y,\ldots,y^{j-1}`$. The trace reconstruction bound gives $`|S_n(x)|\le2p^{2\delta}`$, hence $`|S_{2n+1}(x)|\le2|S_n(x)|^2\le8p^{4\delta}`$. Take $`q=p^2`$ and $`N=\lceil(C+\delta)\log q\rceil`$. For large $`p`$, $`N\ge2n+1`$ and $`|S_N(x)|\le2^{N-2n-1}8p^{4\delta}\le q^{4\delta}`$. The largest fair-word mass is therefore at least $`q^{-4\delta}`$. The finite-field lifting theorem supplies a monic irreducible nontorsion unit polynomial $`P`$ with root $`x`$ modulo $`p`$, degree at most $`32\delta\log_2 q`$, and the following bound. At any complex root $`\alpha`$ of $`P`$, each modular word value at width $`N`$ has at most $`\exp(NE)`$ distinct native values, where
```math
 w=\frac{\log2}{32\delta},\qquad E=K(1+w)e^{-2w}
```
for an absolute $`K`$. In particular $`\log |S_N(\alpha)|/N=O(u)`$. The ordinary binary maximum-atom bound gives $`|S_N(\alpha)|\ge\exp(N I(H))`$, where $`H=\log M(\alpha)`$, $`I`$ is increasing and $`I(H)=H+O(H^2)`$ at zero. Thus $`H=O(u)`$, uniformly in the degree. Smyth's theorem makes $`P`$ reciprocal for small enough $`u`$. [Finite-field lifting](testing-lehmer-on-the-nonsplit-norm-one-tori.md#lifting-a-small-support-in-any-finite-field) · [Native maximum-atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

Write $`\mathcal T_j(\alpha)`$ for binary sums of $`\alpha^i+\alpha^{-i}`$, $`1\le i\le j`$. Multiplying each such word by $`\alpha^n`$ at width $`n`$ gives a binary polynomial using the disjoint pairs of positions $`n-i,n+i`$. Its modular value is $`x^n`$ times the scalar trace sum. Padding this word with zeros to width $`N`$ therefore gives
```math
           \frac{\log|\mathcal T_n(\alpha)|}{n}
                \le \frac{\delta\log p+NE}{n}\le u+3E\,            \tag{2}
```
for $`u<1/4`$ and large $`p`$. This transfer incurs the fiber error once for each scalar value and applies at each prime. For fixed $`C`$, $`E=o(u^j)`$ as $`u\downarrow0`$ for every fixed $`j`$.

## Packing the whole prefix of a reciprocal trace

Let $`\alpha`$ now be any reciprocal nontorsion algebraic unit of degree $`2d`$. Write $`r`$ for the number of strictly contracting conjugates, with complex roots counted separately. Reciprocity gives $`1\le r\le d`$. Put $`J=(1-e^{-2H})/2`$. For integers $`m\ge1`$ and $`n\ge5m+3`$ we prove the absolute estimate
```math
 \log|\mathcal T_n(\alpha)|\ge\log|\mathcal T_m(\alpha)|
                         +(n-m)J-O(mH+r).                         \tag{3}
```

Use the real companion of the contracting roots in the coordinates in which its infinite controllability Gramian is the identity. Writing $`A`$ for the resulting $`r\times r`$ matrix, we have $`|\det A|=a=e^{-H}`$, $`AA^\mathsf T=I-\Delta^2vv^\mathsf T`$, $`\|v\|=1`$, $`\Delta^2=1-a^2`$, and $`\sum_{i\ge0}\Delta^2 A^ivv^\mathsf T(A^i)^\mathsf T=I`$. In particular $`\|A\|\le1`$. Use signed digits, which give an invertible affine change at each width, and put $`h=a\Delta`$. A trace digit at $`j`$ is represented by $`b_j=h(A^j+A^{-j})v`$. Since $`P(A)=0`$, native equality implies equality in these coordinates. In fact the representation is injective on native values, since each nonzero element of the field acts by an invertible matrix. [Stable companion construction](binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy)

Set $`k=n-m`$. Normalize the full sum by $`A^n`$, let $`P_m`$ be the finite set of vectors $`A^m\sum_{j=1}^m\epsilon_j b_j`$ with $`\epsilon_j=\pm1`$, and put $`Z=\mathop{\mathrm{conv}} P_m`$. The prefix contributes $`A^k P_m`$. The normalized suffix equals $`Y+A^k W`$, where
```math
 Y=\sum_{j=m+1}^n h\epsilon_j A^{n-j}v,\qquad
 W=A^{2m+1}\sum_{j=m+1}^n h\epsilon_j A^{j-m-1}v .
```
For independent signs of any prescribed means, $`\mathbb E\|W-\mathbb EW\|^2\le r`$ by the Gramian identity.

We first arrange that the possible means of the **whole suffix** cover enough volume. Put $`s=\lfloor k/2\rfloor`$ and $`e=k-2s\in\{0,1\}`$. For $`1\le j\le m`$ prescribe the means $`t_j/2`$ at $`2s-j,2s+j`$ and $`ct_j/2`$ at $`s-j,s+j`$, where $`|t_j|\le1`$ and $`c\in[-1,1]`$. The four strings are disjoint and lie in the suffix because $`s\ge2m+1`$. All other means are zero. Factoring the two terms symmetric about each center gives the set of total means
```math
 \tfrac12 LZ,\qquad L=A^e f_c(A^s),\qquad
 f_c(w)=1+w^4+cw(1+w^2).
```
There is a common $`c`$ for which $`|\det L|\ge e^{-H}c_0^r`$ with absolute $`c_0>0`$, and $`\|L\|\le4`$. Indeed for $`|w|\le1`$ write $`a_0=1+w^4`$, $`a_1=w(1+w^2)`$. If both moduli were below $`1/4`$, then $`|1-w^2|=|a_0-wa_1|<1/2`$, giving $`|1-w^4|<1`$ and contradicting the bound on $`a_0`$. The uniform mean over $`c\in[-1,1]`$ of $`\log|a_0+ca_1|`$ is bounded below absolutely. When $`|a_1|<|a_0|/2`$ this follows directly. Otherwise use $`|a_1|\ge1/8`$ and the lower bound $`-1`$ for the mean of $`\log|c-z|`$ for complex $`z`$, attained at $`z=0`$. Sum over the eigenvalues of $`A^s`$ with multiplicity before choosing $`c`$.

Take a maximal $`\sqrt r`$-separated set of $`D`$ means in $`LZ/2`$. For any fixed absolute $`b>0`$, its covering by balls of radius $`\sqrt r`$ gives
```math
            \mathop{\mathrm{vol}}(2Z+B(0,b\sqrt r))
                        \le |\det L|^{-1}D\,C_b^r.                 \tag{4}
```
In fact applying $`L`$ places the body inside $`2LZ+B(0,4b\sqrt r)`$, covered by $`D`$ balls of radius $`(4+4b)\sqrt r`$. Their individual volumes are at most $`C_b^r`$.

For each chosen mean use independent signs with the specified biases, then mix these $`D`$ laws uniformly. In each law retain the event $`\|W-\mathbb EW\|\le2\sqrt r`$, of probability at least $`3/4`$. Let $`G`$ be an independent standard Gaussian vector with density $`\varphi_r`$. For one sign of mean $`\mu`$, the density of $`AG+h(\epsilon-\mu)v`$ relative to $`\varphi_r`$ is at most $`\exp(H-(1-|\mu|)^2J)`$. In the distinguished coordinate its exact ratio is $`a^{-1}e^{-t^2/2}\mathbb E\exp(t(\epsilon-\mu)-\Delta^2(\epsilon-\mu)^2/2)`$, with $`t=h\langle v,y\rangle/a^2`$. The centered sign has moment generating function at most $`e^{t^2/2}`$ and $`|\epsilon-\mu|\ge1-|\mu|`$. Iterating the density bound through $`k`$ steps, at most $`4m`$ biased, bounds the density of $`Y+A^k(\mathbb EW+G)`$ under this law by
```math
                e^{k(H-J)+4mJ}\,
                \varphi_r\big(y-\mathbb E(Y+A^kW)\big).
```
The centering uses the mean for this particular law. For $`D`$ centers separated by $`\sqrt r`$, the sum of their translated Gaussian densities is at most $`C_1^r`$ everywhere. Disjoint radius-$`\sqrt r/2`$ balls give at most $`(2t+3)^r`$ centers in the shell from $`t\sqrt r`$ to $`(t+1)\sqrt r`$, whose Gaussian weight decays as $`e^{-rt^2/2}`$. [Ordinary Gaussian packing bound](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#packing-disjoint-translates-of-an-entire-shorter-support)

For any translate of $`A^k(2Z)`$, consider the event that the suffix lies in it and the retained condition holds. On this event the smoothed variable $`Y+A^k(\mathbb EW+G)`$ lies in the corresponding translate enlarged by $`A^kB(0,4\sqrt r)`$ whenever $`\|G\|\le2\sqrt r`$, independently with probability at least $`3/4`$. Integrate the mixed density bound over this enlarged translate. Its volume contains a factor $`|\det A|^k=e^{-kH}`$, and (4) cancels the factor $`1/D`$ in the mixed density. Every translate consequently receives retained mass at most $`\exp(-kJ+O(mH+r))`$.

Finally choose a maximal disjoint family of translates of $`A^kP_m`$ centered at actual suffix words. Their differences $`A^k(P_m-P_m)\subseteq A^k(2Z)`$ cover the suffix support after translation by the chosen centers. The family must cover retained mass at least $`3/4`$, so it contains at least $`\exp(kJ-O(mH+r))`$ centers. Each disjoint translate contributes the entire native prefix cardinality, proving (3).

## Counting the native labels

The field $`F=\mathbb Q(\alpha+\alpha^{-1})`$ has degree $`d`$. Every $`2d`$ consecutive powers of $`\alpha`$ form a rational basis of $`\mathbb Q(\alpha)`$, and their traces span $`F`$. Thus
```math
                  |\mathcal T_{2d\ell}(\alpha)|\ge(1+\ell)^d .
```
Indeed choose a basis from each of the $`\ell`$ blocks. An independent ordered list of $`i`$ vectors has at least $`\ell(d-i)`$ possible extensions. Counting unordered independent sublists gives at least $`(1+\ell)^d`$ of them. The number of subset sums dominates the number of independent sublists by deletion and projection along one vector at a time. [Independent-sublists bound](counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials)

We already have $`d/n=O(u)`$ from lifting. Applying the last estimate with $`\ell=\lfloor n/(2d)\rfloor`$ and using (2) improves this to $`d/n=O(u/\log(1/u))`$. Now take $`\ell=\lfloor1/u\rfloor`$ and $`m=2d\ell`$. For sufficiently small fixed $`u`$ and large $`p`$ this gives $`5m+3\le n`$. Since $`H=O(u)`$, $`mH=O(d)`$, $`r\le d`$ and $`J\le H`$. Equations (2) and (3) give
```math
 \frac d n\big(\log(1/u)-O(1)\big)\le u+3E-J .
```
We have $`H=J(1+O(u))`$. Multiply by $`H`$ and use $`J(u+3E-J)\le(u+3E)^2/4`$. Because $`E=o(u^3)`$, increasing an absolute constant $`K_0`$ gives
```math
                 \frac{dH}{n}\le\frac{u^2}{4(\log(1/u)-K_0)}.    \tag{5}
```
All implicit constants preceding (5) can be taken absolute once $`u`$ is small enough in terms of $`C`$.

For each fixed log-measure cap $`h>0`$ below the logarithm of the plastic number, the number of normalized degree-$`2d`$ integer polynomials of measure at most $`e^h`$ is at most $`\exp(dh(1+o_d(1)))`$. Partition the possible interval $`H=O(u)`$ into finitely many bins of width at most $`\eta`$, keeping their upper endpoints below this threshold. Applying the polynomial bound at the upper endpoints costs at most $`d\eta`$ in the leading logarithm. Bounded degrees give finitely many choices by the coefficient bound. There are $`O_C(\log p)`$ possible degrees and at most $`2d`$ reduced roots per polynomial. After division by $`\log p`$, the bin cost is $`O_C(\eta)`$ and factors polynomial in $`\log p`$ disappear. Take the prime limsup first and then $`\eta\downarrow0`$. Since $`n/\log p\to C`$, (5) proves (1). [Dubickas–Konyagin, Theorem (ii), p. 327](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

## Parameters with many small starting phases

For a law on $`V\in\mathbb F_{p^2}`$ and $`j\ge2`$ take $`j`$ independent copies. Sum their scalar $`j`$-fold collision probabilities over the $`p+1`$ projection directions, one for each kernel line. The sum is exactly
```math
  (p+1)\Pr(V_1=\cdots=V_j)
  +\Pr\big(\dim_{\mathbb F_p}\langle V_i-V_1:2\le i\le j\rangle=1\big).
```
A zero difference span is killed by every direction, a line by one, and the whole plane by none. Let $`q_x=\mathop{\mathrm{ord}}(x)`$. The projections $`v\mapsto x^a v+x^{-a}v^p`$ over one period have each represented kernel exactly $`g=\gcd(2,q_x)`$ times, because two phases agree in direction precisely when $`x^{2(a-b)}=1`$.

Use the uniform law on the distinct elements of $`S_n(x)`$ and take $`j=2`$. If $`B`$ phases in one period have scalar support at most $`p^\delta`$, each contributes at least $`p^{-\delta}`$ to its collision probability. Subtract the common diagonal $`1/|S_n(x)|`$ from each and sum over these phases. A pair of distinct elements can contribute for at most $`g`$ phases, so
```math
 B\big(p^{-\delta}-1/|S_n(x)|\big)\le g.
```
In particular $`B\ge4p^\delta`$ gives $`|S_n(x)|\le2p^\delta`$. The number of eligible parameters satisfying this persistent smallness condition has (1) with $`8C`$ in place of $`4C`$ and possibly a larger absolute $`K_0`$. To see this at every prime, apply the same finite-field fiber lift to the ordinary word at $`N'=\lceil(C/2+\delta)\log(p^2)\rceil`$, padding the width-$`n`$ word. The enlarged support has size at most $`2^{N'-n}2p^\delta\le(p^2)^{2\delta}`$ for large $`p`$. Thus $`\log |S_n(\alpha)|/n\le u+o(u^3)+O(1/n)`$, where the small-$`u`$ error comes from the fiber bound. For the ordinary word each block of $`2d`$ powers has rank $`2d`$. The ordinary prefix packing bound (5) in the reference below loses $`O(d)`$ at $`m=2d\lfloor1/u\rfloor`$, because $`mH=O(d)`$ and $`r\log(2+mJ/r)=O(d)`$. Consequently $`2dH/n`$ satisfies the right side of (5) here, while the polynomial count still costs $`dH`$. This gives the asserted factor of two. [Ordinary prefix packing and degree optimization](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#packing-disjoint-translates-of-an-entire-shorter-support)
