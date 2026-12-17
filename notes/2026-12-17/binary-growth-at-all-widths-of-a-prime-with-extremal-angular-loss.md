# Binary growth at all widths of a prime with extremal angular loss

For a prime $`p`$ write $`L=\ln p`$, $`n=\lceil\log_2 p\rceil`$ and $`a=\lfloor\log_2 n\rfloor`$. For a multiplier $`z`$ define the angular loss at width $`m`$ by

~~~math
 E_m(z)=-\ln\left(\frac1p\#\left\{\xi\in\mathbb F_p:
 \left|\sum_{j=0}^{m-1}e^{2\pi i\xi z^j/p}\right|\ge m-1\right\}\right).
~~~

Let $`Y_{m,B}(z)`$ count distinct sums on these sites when each digit is an integer from zero through $`B-1`$. Let $`h_{m,s}(z)`$ be the Rényi entropy in nats of the ordinary independent fair binary word, of any order $`0\le s\le\infty`$. Order zero is log support, order one is Shannon entropy and order infinity is minus the logarithm of the largest atom.

Set $`F(t)=(\ln t/\ln\ln t)^3`$ for large $`t`$ and let $`\mathcal D`$ be the lower limit of $`F(\deg\alpha)\ln M(\alpha)`$ over nontorsion algebraic units of degrees tending to infinity. Louboutin's degree bound gives $`\mathcal D\ge9/4`$. Suppose $`\mathcal D`$ is finite and at the original prime and multiplier one observes

~~~math
                    \mathrm{ord}_p(x)\ge n,\qquad
                    F(a)\frac{E_a(x)}a\longrightarrow\mathcal D .
                    \tag{1}
~~~

These are conditional statements along primes tending to infinity. The earlier sharp angular estimate gives existence of such inputs if $`\mathcal D`$ is finite. [Extremal examples and the lower bound](../2026-12-16/independent-short-fourier-phases-at-unusually-slow-binary-multipliers.md#a-sharper-bound-when-the-observed-fourier-count-is-subexponential-in-loss) · [Louboutin's asymptotic constant recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

**Theorem.** A monic irreducible unit polynomial $`P`$ marked at $`x`$ has degree $`d`$ and log Mahler measure $`H`$ with

~~~math
 F(a)H\longrightarrow\mathcal D,\qquad
 \frac{\ln d}{\ln a}\longrightarrow1,\qquad d\ln a=o(aH).
 \tag{2}
~~~

For every fixed $`\epsilon>0`$, uniformly in all integers $`m\ge\epsilon a`$, all $`B\ge2`$ and all $`s\in[0,\infty]`$,

~~~math
 \begin{aligned}
 E_m(x)&=(1+o(1))\min\{mH,L\},
 \\ h_{m,s}(x)&=(1+o(1))\min\{mH,L\},
 \\ \ln Y_{m,B}(x)&=(1+o(1))\min\{mH+d\ln B,L\}.
 \end{aligned}                                                        \tag{3}
~~~

In particular $`H`$ in (3) can be replaced by $`E_a(x)/a`$. The coefficient $`d`$ of the alphabet term comes from independent residue classes in a power basis. The saturation value $`L`$ in these asymptotics allows support of size $`p^{1-o(1)}`$.

At all sufficiently late inputs $`P(T^u)`$ is irreducible **for every positive integer $`u`$**. Given any integers $`u\ge1`$ satisfying $`ud\ln a=o(aH)`$, the same formulas hold simultaneously for every solution $`y^u=x`$ in the original prime field, replacing $`x`$ by $`y`$ and $`d`$ by $`ud`$ in (3). The value of $`H`$ stays the same.

## Degree and measure at an extremal input

By (1), $`E_a=o(a)`$. Here is the marked-source argument. A counted frequency has unit phases $`z_j=e^{2\pi i\xi x^j/p}`$ with $`\sum_j|z_j-w|^2\le2`$ about the direction $`w`$ of their sum. Each adjacent pair satisfies $`|z_j+z_{j+1}|\ge1`$. Thus $`q_j=|z_j+z_{j+1}|^2/4`$ lies in $`[1/4,1]`$, and $`\sum(1-q_j)=\sum |z_j-z_{j+1}|^2/4\le2`$. Since $`-\ln q\le2(1-q)`$ on this interval, the product of the $`q_j`$ is at least $`e^{-4}`$. Rescaling $`\xi`$ by $`x-1`$ and applying character orthogonality gives

~~~math
 E_a(x)\ge -\ln R_{a-1}(x)-4 ,
 \tag{4}
~~~

where $`R_j`$ is the probability that two fair binary words agree. The same proof works at every width at least two and every multiplier different from zero and one.

Consequently $`R_{a-1}>2^{-(a-1)}`$ eventually. Trim a nontrivial binary collision to a monic signed polynomial of degree below $`a`$ with unit constant. Choose a monic irreducible factor $`P`$ vanishing at $`x`$ modulo $`p`$, and a complex root $`\alpha`$. Its log measure $`H\le(\ln a)/2`$ by Parseval and Jensen. A cyclotomic factor of order $`k`$ has $`\varphi(k)\ge\sqrt{k/2}`$ and a marked root has order dividing $`k`$, so its degree would exceed $`a`$. All returning binary differences at this width vanish at $`\alpha`$. Otherwise their nonzero integral norm, divisible by $`p`$, would have log absolute value at most $`d\ln a+aH<L`$. The converse follows by reduction. The native largest-atom bound at width $`t`$ is $`e^{-t I(H)}`$ with $`I`$ increasing, positive for $`H>0`$ and $`I(H)/H\to1`$ at zero. Applying (4) gives $`H\to0`$, $`H\le(1+o(1))E_a/a`$, and hence $`d\to\infty`$ by bounded-degree finiteness. [Native largest-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Since $`d<a`$ and $`F`$ eventually increases, the definition of $`\mathcal D`$ gives

~~~math
 \mathcal D\le\liminf F(d)H\le\limsup F(a)H\le\mathcal D .
~~~

In particular $`F(d)/F(a)\to1`$, which gives $`\ln d/\ln a\to1`$ by monotonicity and $`F(a^\theta)/F(a)\to\theta^3`$ for fixed $`0<\theta<1`$. To obtain the sharper last assertion of (2), use the joint degree and measure bound for the observed span of short phase rows. At $`M(P)<6/5`$, maximizing its right side at the smallest allowed rank $`d`$ gives

~~~math
 E_a(x)\ge(a-1-d)H+\tfrac12 d\ln d-O(d).
~~~

As $`E_a\sim aH`$ and $`d\to\infty`$, it follows that $`d\ln d=o(aH)`$ and hence $`d\ln a=o(aH)`$. [Projected span bound, (4)](../2026-12-15/the-degree-cutoff-from-projecting-near-maximal-prime-frequencies.md#the-cost-of-a-marked-polynomial)

## Exact alphabets before reduction

If $`\alpha=c^q`$ in $`K=\mathbb Q(\alpha)`$ for any prime $`q`$, then $`c`$ is a unit of degree $`d`$, since $`K=\mathbb Q(c)`$, and $`\ln M(c)=H/q\le H/2`$. Infinitely many such inputs would contradict $`F(d)H\to\mathcal D>0`$. The same excludes $`-\alpha`$ being a square in $`K`$. In particular the exceptional obstruction $`\alpha=-4c^4`$ is excluded because $`(2c^2)^2=-\alpha`$. The binomial irreducibility criterion over $`K`$ and the degree tower give irreducibility of $`P(T^u)`$ for all $`u`$ at once. Its log measure is $`H`$ by substitution. [Capelli's criteria, Theorems 8.1 and 8.2](https://arxiv.org/pdf/0904.3057#page=27)

Write $`z=x`$ or take any of the indicated preimages. Its marked source $`\beta`$ has degree $`D=d`$ or $`D=ud`$ respectively, log measure $`H`$, and $`D\ln a=o(aH)`$. Throughout $`m\ge\epsilon a/2`$ one has $`m\ge D`$ eventually and

~~~math
                         D\ln(2m)=o(mH)
 \tag{5}
~~~

uniformly, because $`\ln(2m)/m`$ decreases for large $`m`$. Distinct native $`B`$-digit endpoints fit in at most $`\exp((m-1)H)(C Bm)^D`$ boxes. Indeed each real and imaginary embedding coordinate at $`\gamma`$ ranges over length at most $`2 Bm\max(1,|\gamma|)^{m-1}`$. Two distinct endpoints in one box of side $`1/2`$ would have difference with nonzero integral norm of modulus below one. The native binary min-entropy is at least $`m I(H)`$.

Put $`b=\lfloor B/2\rfloor`$. The sums $`b v+\sum_{j<D} c_j\beta^j`$ with $`v`$ any native binary endpoint and $`0\le c_j<b`$ use allowed digits and are all distinct. Indeed $`1,\beta,\ldots,\beta^{D-1}`$ form an integral basis of the order $`\mathbb Z[\beta]`$ as an abelian group. Reduction in this order modulo $`b`$ fixes the $`D`$ digits, after which it also fixes $`v`$ by subtraction and division. Thus the native support has size at least $`b^D e^{m I(H)}`$. Since $`b\ge B/3`$, (5) shows that its logarithm is $`(1+o(1))(mH+D\ln B)`$ uniformly in $`B`$. Every collision-free transfer asserted below uses the elementary norm test

~~~math
                     (m-1)H+D\ln(Bm)\lt L .
 \tag{6}
~~~

Under (6) every nonzero difference at $`\beta`$ has norm of modulus less than $`p`$ and remains nonzero at $`z`$, so the entire native endpoint partition transfers.

For the angular cost, the $`D`$-dimensional phase ellipsoid at $`\beta`$ gives at every reducing prime and every $`m\ge D`$ the upper bound

~~~math
 E_m(z)\le(m-1)H+D\ln(2\pi\sqrt{mD}).
 \tag{7}
~~~

Indeed, use the columns of power-basis coordinates of the $`m`$ powers. Their first $`D`$ columns are the identity, so the ellipsoid with phase norm at most $`1/(4\pi)`$ embeds in the $`D`$-torus. A translate contains at least its volume times $`p`$ points of the prime subgroup. Subtracting a common point gives distinct counted frequencies. Hadamard's inequality in the conjugate embedding bounds the volume denominator by $`m^{D/2}e^{(m-1)H}`$ since the discriminant is a nonzero integer. The unit $`D`$-ball contains a cube of side $`2/\sqrt D`$, proving (7). [Phase ellipsoid and its bound, (3)](../2026-12-14/the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#a-lower-bound-from-any-marked-unit-polynomial)

## The joint profile through saturation

Take first the widths with $`mH\le(1-\eta)L`$ for a fixed $`0<\eta<1`$. For binary digits, (5) gives (6). Thus $`-\ln R_{m-1}(z)\ge(m-1)I(H)`$ by the native atom bound, and (4), (5) and (7) give $`E_m(z)\sim mH`$. The fair binary min-entropy is at least $`mI(H)`$ and its log support is at most $`mH+O(D\ln m)`$. This sandwiches all Rényi orders uniformly. At every later width all these quantities are nondecreasing and at most $`L`$. For the angular cost this follows from the triangle inequality, since the modulus of the phase sum increases by at most one per new site. For fair words, convolution increases every Rényi entropy because it is an average of translates of the previous probability vector. Keeping the prefix $`\lfloor(1-\eta)L/H\rfloor`$ proves both of the first two lines of (3) by letting $`\eta\downarrow0`$.

For general $`B`$ put $`S=mH+D\ln B`$. If $`S\le(1-\eta)L`$, (5) again gives (6), and the native count proves the required asymptotic directly. For $`S>(1-\eta)L`$ the upper bound is $`L`$. If $`mH\ge(1-2\eta)L`$, the binary profile already gives a lower bound of $`(1-2\eta-o(1))L`$. Otherwise choose the integer part of $`\exp(((1-\eta)L-mH)/D)`$ as a smaller alphabet. It lies between two and $`B`$ for all sufficiently large inputs since $`D=o(L)`$. Rounding costs at most $`D\ln2=o(L)`$ on the log scale. The previous regime for this alphabet gives a lower bound of $`(1-\eta-o(1))L`$. Taking $`\eta\downarrow0`$ proves the last line of (3).

The theorem concerns the structure of inputs attaining a finite asymptotic constant. A uniform positive exponential growth rate for the original binary words remains open.

## Realizing the profile on a growing coset at an exact width

When $`\mathcal D`$ is finite, the prime and multiplier in (1) can be chosen with $`n=2^a`$ and $`a`$ itself a power of two. Moreover, at that prime there is an entire coset of at least $`\ln a`$ multipliers attaining the same normalized constant up to $`o(1)`$ uniformly. All of them have order greater than $`p^{1/2+1/a^{16}}`$. Their indices are all divisible by a growing integer, and all but at most one have the same exact order.

Choose units of degrees $`d\to\infty`$ and log measures $`H`$ with $`F(d)H\to\mathcal D`$. Let $`a`$ be the least power of two at least $`d(\ln d)^7`$, put $`n=2^a`$, $`X=2^{n-1}`$, and take the first prime $`b\ge\ln a`$. Set $`M=2b^2`$ and $`E=\mathbb Q(\alpha^{1/M},\zeta_M)`$. Its degree is at most $`dM^2`$. Its log discriminant is $`O(dM^2\ln(2dM))`$. Indeed a minimal polynomial for $`\alpha^{1/M}`$ divides $`P(T^M)`$ for the minimal polynomial $`P`$ of $`\alpha`$, has degree at most $`dM`$, and has log measure at most $`H`$. Hadamard on its Vandermonde matrix bounds the log discriminant of this first field by $`dM\ln(dM)+2dM H`$. On adjoining $`\zeta_M`$, the relative discriminant divides the discriminant of its minimal polynomial over the first field, which divides the discriminant of $`T^M-1`$. The tower discriminant formula gives the claim.

Writing $`D=[E:\mathbb Q]`$, we thus have $`\ln|\mathrm{disc}(E)|+D\ln D=o(a)`$. The absolute prime ideal theorem of Thorner and Zaman at $`X`$ and $`2X`$ has relative error $`o(1)`$. By (1-4) of that paper any exceptional zero has $`(1-\beta)^{-1}\le\exp(o(a))`$, whereas $`\ln X`$ has order $`2^a`$. Its contribution is negligible. Removing the at most $`D\sqrt{2X}`$ ideals of higher residue degree and allowing $`D`$ ideals per rational prime gives a proportion $`\gg1/(dM^2)`$ of rational primes in $`(X,2X]`$ with $`M\mid p-1`$ and $`x=\alpha\bmod\mathfrak p`$ an $`M`$th power. This bound is uniform in the chosen units. [Thorner and Zaman, Theorem 1.1 and (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf)

One can impose the stated order lower bound on $`x`$. Set $`V=\sqrt X/a^2`$, $`Z=(2X)^{1/2+1/a^{16}}`$. The norms of $`\alpha^j-1`$ for $`j\le V`$ exclude a proportion $`O((dV+HV^2)/X)=o(1/a)`$ of primes. Ford's shifted-prime divisor bound for $`p-1`$ in $`(V,Z]`$ costs $`O(a^{-16\delta_F})=o(1/a)`$ since $`\ln(Z/V)/\ln V\asymp a^{-16}`$ and $`\delta_F>1/16`$. These costs are negligible relative to $`1/(dM^2)\gg1/a`$. [Order sieve and parameter conditions](independent-rows-of-arbitrarily-slowly-growing-length-in-a-prime-cycle.md#finding-the-prime-and-the-fiber-at-the-prescribed-width)

For any of the $`b`$ solutions of $`y^b=x`$, an irreducible factor of $`P(T^b)`$ marked at $`y`$ has degree at most $`bd`$ and log measure at most $`H`$. Estimate (7) at width $`a`$ gives $`E_a(y)/a\le H+O(bd\ln a/a)`$, uniformly. Here $`F(a)/F(d)\to1`$ and $`F(a)bd\ln a/a\to0`$. The earlier lower bound (3) in the independent-phases note gives $`\liminf F(a)E_a(y)/a\ge\mathcal D`$ since $`E_a(y)=o(a)`$ and $`2E_a(y)/\ln a<a`$ eventually. This proves (1) for the entire coset, including the base $`x`$ by the same argument with $`b=1`$ in the estimate. Every $`y`$ is a $`(2b)`$th power, and at least $`b-1`$ have order $`b\,\mathrm{ord}_p(x)`$. The intervals used here prescribe the exact binary width as well as the angular width. [Sharp short-width lower bound](../2026-12-16/independent-short-fourier-phases-at-unusually-slow-binary-multipliers.md#a-sharper-bound-when-the-observed-fourier-count-is-subexponential-in-loss)
