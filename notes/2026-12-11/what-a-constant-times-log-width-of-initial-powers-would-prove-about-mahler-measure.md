# What a constant times the logarithm of the binary width would prove about Mahler measure

Write $`K_n(y)`$ for the number of subset sums of $`1,y,\ldots,y^{n-1}`$ in the prime field and let $`X=2^n`$. For a constant $`C>0`$ consider the following property. There are constants $`b,\eta>0`$ such that, for every sufficiently large $`n`$, outside at most $`O(X^{1-\eta})`$ primes $`X<p<2X`$, every $`y\in\mathbb F_p^\times`$ of order greater than $`p^{1/3}`$ has
```math
      \max_{1\le k\le\lfloor C\ln n\rfloor}\ln K_n(y^k)\ge bn.           \tag{1}
```
There is a threshold at $`C=1`$.

* For each fixed $`0<C\le1`$, (1) is equivalent to Lehmer's conjecture.
* For each fixed $`C>1`$, (1) is equivalent to the following log-degree bound on all nontorsion algebraic units $`\alpha`$:
```math
               (\ln M(\alpha))\ln(2[\mathbb Q(\alpha):\mathbb Q])\ge c
                            \quad\text{for an absolute }c>0.              \tag{2}
```

Unconditionally, for $`T\ge(1+\epsilon)\ln n`$ and $`\mathrm{ord}_p(y)\ge\kappa n`$, the maximum rate over the first $`T`$ powers is
```math
      \gg_{\epsilon,\kappa}\min\!\left\{
           T\left(\frac{\ln\ln n}{\ln n}\right)^3,              \frac{(\ln\ln n)^{3/2}}{\ln n\sqrt{\ln\ln\ln n}}\right\}
```
at **every prime**. The final section proves this by comparing two unit polynomials at a common prime-field root. Equation (8) also reaches the second rate with only $`O_\epsilon(\ln n/\ln\ln n)`$ preselected strides of size up to $`(1+\epsilon)^2(\ln n)^2`$.

The size of the exceptional-prime set is part of these statements. The converse above the threshold uses $`X^{1-o(1)}`$ witnesses at a prescribed sequence of prime dyads; those lower bounds need not give positive relative density. Below and at the threshold the converse gives the larger lower count $`\gg_b X/(\ln X\ln\ln n)`$ along suitable dyads. The log-degree bound remains stronger than the known general bound of Dobrowolski.

## Transfer a low maximum at all strides to one algebraic unit

Fix $`0<b<(\ln2)/2`$ and $`C>0`$. Except at $`O_C(n^{O_C(1)}e^{2bn})`$ primes in the dyad, if a high-order mark violates (1) then there is one nontorsion unit $`\alpha`$ of degree $`d<n`$ that reduces to $`y`$ and satisfies
```math
       |S_n(\alpha^k)|\le2e^{bn}
                       \quad(1\le k\le\lfloor C\ln n\rfloor),            \tag{3}
```
where $`S_n`$ is the ordinary characteristic-zero binary support. The exponent of the polynomial factor is immaterial to the power saving.

For the averaging proof draw the polynomial difference $`F`$ of two independent fair binary words of length $`n`$. Omit draws that are identically zero. Trim initial powers of the variable and normalize the leading sign. For every distinct noncyclotomic integral irreducible factor $`P`$ of $`F`$ and every tested exponent $`k`$, use one canonical input representative of each distinct endpoint at $`\alpha^k`$, for a root $`\alpha`$ of $`P`$. Draw two of those representatives independently and uniformly. If the native endpoints differ, charge each dyadic prime dividing the nonzero resultant of $`P(Z)`$ and their difference evaluated at $`Z^k`$. The log absolute value is at most $`(\deg P)\ln n+kn\ln M(P)`$. Parseval and Jensen give $`M(P)\le\sqrt n`$ and there are at most $`n`$ factors. Thus the total expected charges summed over primes, strides and factors are $`n^{O_C(1)}`$.

If $`y`$ violates (1), a nonzero original difference vanishes at $`y`$ with probability at least $`K_n(y)^{-1}-2^{-n}\ge e^{-bn}/2`$ for large $`n`$. Such a difference has a marked noncyclotomic factor: a reduced root of a degree-$`<n`$ cyclotomic factor has order at most $`2n^2`$, by $`j\le2\varphi(j)^2`$ and reduction of roots of unity. The monic factors left after trimming are unit polynomials. If every candidate factor marked at $`y`$ fails (3), one of its strides has more than $`2e^{bn}`$ native representatives. Their modular equality probability is at least $`1/K_n(y^k)>e^{-bn}`$ by Cauchy–Schwarz, and equal representatives cost less than $`e^{-bn}/2`$. Therefore this prime's total expected charge is at least $`e^{-2bn}/4`$. Counting all such primes proves the assertion. [Canonical representative sieve](a-product-bound-for-ordinary-binary-sums-at-two-strides.md#transferring-actual-support-sizes-through-a-common-marked-factor)

The dimension-independent finite native atom bound gives $`n^{-1}\ln|S_n(\alpha^k)|\ge I(H_k)`$ for $`H_k=\ln M(\alpha^k)`$, where $`I`$ is continuous and strictly increasing from zero to $`\ln2`$ with $`I(v)=v+O(v^2)`$ near zero. In particular for sufficiently small $`b>0`$, (3) implies $`H_k\le I^{-1}(2b)`$ for all sufficiently large $`n`$. This cap tends to zero with $`b`$. [Finite native atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Above the threshold

Write $`C=1+\epsilon`$ with $`\epsilon>0`$. The product of the primes in
$`[(\epsilon/2)\ln n,(1+\epsilon)\ln n]`$ is $`n^{1+\epsilon/2+o(1)}>n`$, by the prime number theorem. Since $`d<n`$, at least one such prime $`q`$ does not divide $`d`$. Set $`E=\mathbb Q(\alpha^q)`$, $`e=[\mathbb Q(\alpha):E]`$ and $`N=N_{\mathbb Q(\alpha)/E}(\alpha)`$. Then $`e\mid d`$ and $`N^q=(\alpha^q)^e`$. Take integers $`u,v`$ with $`ue+vq=1`$. The unit
```math
                 \gamma=N^u(\alpha^q)^v\in E
```
satisfies $`\gamma^q=\alpha^q`$. It is nontorsion and $`[\mathbb Q(\gamma):\mathbb Q]\le[E:\mathbb Q]`$. Absolute heights therefore give
```math
      \ln M(\gamma)\le\frac{H_q}{q},\qquad
      (\ln M(\gamma))\ln(2\deg\gamma)
                  \le (2/\epsilon+o(1)) I^{-1}(2b).                      \tag{4}
```
If (2) holds, choose $`b`$ small enough that the right-hand side is below $`c`$, and also $`2b<\ln2`$. At every prime admitting the transfer this excludes a violation. The remaining prime count has a fixed power saving by (3). In this direction the order threshold $`2n^2`$ suffices. [Relative norm at rough strides](the-sharp-number-and-spacing-of-integer-strides-with-small-binary-support.md#all-exceptional-strides-are-small-multiples-of-divisors-of-one-degree)

Conversely, if (2) fails, take units $`\alpha`$ with $`H\ln(2d)\to0`$, where $`H=\ln M(\alpha)`$. Northcott's theorem gives $`d\to\infty`$. Take the prescribed width $`n=\lceil d(\ln(2d))^4\rceil`$ and $`X=2^n`$. The effective short-dyad theorem supplies $`X^{1-o(1)}`$ primes there admitting a degree-one reduction $`y`$ with order $`>p^{1/3}`$. At all these reductions, without any further sieve, the native conjugate-box bound gives
```math
                 \frac{\ln K_n(y^k)}n\le kH+
                                    \frac{d\ln(C_0 n)}n .
```
Indeed in the ambient field of degree $`d`$ the expanding logs of the conjugates of $`\alpha^k`$ sum with multiplicities to $`kH`$. Here $`\ln n\sim\ln d`$ and $`d\ln(C_0 n)/n=o(1)`$. Thus the right-hand side is $`o(1)`$ uniformly for $`1\le k\le C\ln n`$ for every fixed $`C`$. The number of witnesses exceeds any exceptional count of the size allowed in (1). [Effective short-dyad reduction](at-what-prime-size-a-small-mahler-measure-is-visible-in-ordinary-binary-sums.md)

## At and below the threshold

If Lehmer holds, every nontorsion algebraic unit has log measure at least some constant $`h_*>0`$. Then (3) at $`k=1`$ and the native bound $`I(h_*)>0`$ exclude any violation at sufficiently small $`b`$. The remaining prime count has a power saving, for every fixed $`C>0`$.

If Lehmer fails, then for every $`b>0`$ a fixed nontorsion unit $`\beta`$ has native binary rate strictly below $`b`$. Indeed the native rate is at most $`\ln M(\beta)`$ by the conjugate-box count. For $`C<1`$ take $`t=\lfloor C\ln n\rfloor`$ and $`m=\mathrm{lcm}(1,\ldots,t)`$. The prime number theorem gives $`m=n^{C+o(1)}`$. On every sufficiently large dyad the moving radical count gives $`\gg_\beta X/(\ln X\ln t)`$ primes with a high-order $`y`$ for which $`y^m`$ is a reduction of $`\beta`$. The proof of its lower bound applies to this $`m`$: eventually every prescribed fixed modulus divides $`m`$, and $`\ln m=O(\ln n)`$. For all $`k\le t`$, the $`m/k`$ exponent classes give ordinary binary words at $`\beta`$ with lengths at least $`\lfloor n/m\rfloor\to\infty`$. Thus all the rates at $`y^k`$ are simultaneously below $`b`$. This violates (1). [Moving radical count for a general source](how-long-every-first-power-of-a-lehmer-radical-can-have-the-same-slow-binary-growth.md#what-the-first-logarithmically-many-powers-detect-at-an-arbitrary-source)

At $`C=1`$ use the negative oscillation $`\psi(t)-t=\Omega_-(\sqrt t\ln\ln\ln t)`$ for the Chebyshev function with all prime powers counted, $`\psi(t)=\ln\mathrm{lcm}(1,\dots,\lfloor t\rfloor)`$. Integer arguments suffice since taking a floor leaves $`\psi`$ unchanged and changes the argument by less than one. On infinitely many integers $`t`$ we have $`\psi(t)\le t-3\ln t`$. Put $`n=\lceil e^t\rceil`$, so $`\lfloor\ln n\rfloor=t`$ and $`m\le n/(\ln n)^2`$. The preceding construction yields the same lower count across all the required strides on those dyads. Infinitely many such violations suffice. [Hardy and Littlewood, section 5, oscillation of the prime-power counting function](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1916.Hardy.pdf#page=66)

## An unconditional bound at every prime

For every fixed $`C>1`$, every sufficiently large prime $`p`$ and every $`y`$ of order $`>2n^2`$,
```math
          \max_{1\le k\le C\ln n}\frac{\ln K_n(y^k)}n
                  \gg_C\frac{(\ln\ln n)^3}{(\ln n)^2},
         \qquad n=\lfloor\log_2p\rfloor .                                \tag{5}
```
This uses all primes, since when the rate is this small the needed comparison of word partitions can be proved by a deterministic norm argument.

Call the maximum $`h`$. If $`h`$ is above the right side of (5) with constant one there is nothing to prove. In the remaining range $`h\ln n=o(1)`$. Set $`r=\lfloor nh/\ln2\rfloor+1`$. The first $`r`$ binary sites already have two equal sums at $`y`$ since $`2^r> K_n(y)`$ and $`r\le n`$ for large $`n`$. Trim their signed difference and take any marked monic irreducible factor $`P`$. Its root $`\alpha`$ is a nontorsion unit of degree $`d\le r-1\le nh/\ln2`$ and initial log measure $`H\le(\ln n)/2`$ by Jensen and Parseval. For every nonzero native signed value of width $`j`$ the log absolute norm is at most $`d\ln j+jH`$. Thus whenever this is less than $`\ln p`$ all binary equalities transfer exactly from $`y`$ to $`\alpha`$ and conversely.

Apply this at $`j=\lfloor n/(4\ln n)\rfloor`$. Indeed $`d\ln j=o(n)`$ and $`jH\le n/8`$. The native lower bound then gives $`I(H)\le j^{-1}\ln K_j(y)\le nh/j=O(h\ln n)=o(1)`$, so $`H=o(1)`$. This makes $`d\ln n+nH<\ln p`$ as well. Transferring at full width and using $`I(H)=H+O(H^2)`$ yields $`H\le(1+o(1))h`$. All error terms are uniform in this range. For all $`k\le C\ln n`$ the analogous log norm **in the original field** is at most $`d\ln n+nkH=o(n)`$. Thus the full ordinary partition at $`y^k`$ agrees with that at $`\alpha^k`$. The same finite atom estimate gives $`H_k\le(1+o(1))h`$, simultaneously.

As above there is a prime $`q\gg_C\ln n`$ among the tested strides with $`q\nmid d`$. Extract the nontorsion unit $`\gamma`$ with $`\ln M(\gamma)\le H_q/q`$ and degree at most $`n`$. The uniform degree-$`\le n`$ form of Dobrowolski's lower bound gives
```math
                  \frac{(1+o(1))h}{q}\gg
                       \left(\frac{\ln\ln n}{\ln n}\right)^3 .
```
This proves (5), with no exceptional-prime or assigned-degree hypothesis. [Dobrowolski, *On a question of Lehmer and the number of irreducible factors of a polynomial*](https://doi.org/10.4064/aa-34-4-391-401)

There is also an all-orders version. If $`y`$ has arbitrary multiplicative order $`t`$, the left side of (5) is at least a constant depending only on $`C`$ times
```math
       \min\!\left(\frac{(\ln\ln n)^3}{(\ln n)^2},
                          \frac{\min(t,n)}{n}\right).
```
Indeed the preceding proof still applies to any nontorsion marked factor. If the chosen factor is a cyclotomic polynomial $`\Phi_s`$, its conductor satisfies $`s\le2d^2<p`$, so its reduced root has exact order $`s=t`$. In the small-rate regime used for (5), $`d\ln n<\ln p`$ makes the whole original partition equal to that at a primitive $`t`$th root. The first $`\min(t,n)`$ powers are distinct roots of unity, with at least $`\exp(\min(t,n)/5)`$ binary sums. This proves the assertion, and gives the full bound (5) whenever $`t\ge n(\ln\ln n)^3/(\ln n)^2`$. [Explicit entropy per distinct root](an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

## A longer list and an every-prime rate of inverse-logarithmic size

Put $`v_n=(\ln\ln n/\ln n)^3`$. For every fixed $`\epsilon>0`$, every sufficiently large prime and every mark of order greater than $`p^{1/3}`$, one has simultaneously at every integer $`T\ge(1+\epsilon)\ln n`$
```math
       \max_{1\le k\le T}\frac{\ln K_n(y^k)}n
               \gg_\epsilon\min\{T v_n,\ v_n^{1/3}\}.                     \tag{6}
```
In particular once $`T\ge(\ln n/\ln\ln n)^2`$, the maximum rate is $`\gg\ln\ln n/\ln n`$ uniformly at every prime. The order restriction here comes from the finite Fourier degree estimate used to reach this scale. Estimate (5) has a separate elementary comparison at the weaker order cutoff.

Let $`h`$ be the left side of (6). It suffices to consider $`h\le\delta v_n^{1/3}`$ for a sufficiently small absolute $`\delta>0`$. Fix a small positive absolute number $`a`$ and put $`x=a\ln(1/h)/h`$. The concentration estimate for one ordinary word gives at least $`p^{1-a/\ln2-o(1)}`$ Fourier frequencies of lazy energy at most $`e^{-x}`$. It applies here since the original support rate is at most $`h`$, and $`\ln(1/h)/h`$ decreases with $`h`$ near zero. Write $`u=n^{-1}\ln(p/N)`$ for the measured deficit with $`N`$ the population at this energy. Thus $`u\le2a`$ for large $`n`$. The finite degree-cost theorem yields a marked nontorsion unit $`\alpha`$ with
```math
                     H\ll a,\qquad
                     d\ll nu/x\ll n h/\ln(1/h).                          \tag{7}
```
The implied constants are absolute. All the preceding estimates hold uniformly along any sequence in the stated range. [Concentration implies a deep Fourier band, equation (2)](how-deep-a-band-of-fourier-frequencies-a-concentrated-binary-sum-forces.md) · [Degree cost of a measured Fourier population, equation (1)](the-degree-cost-of-many-low-modes-at-an-inverse-logarithmic-cutoff.md)

First choose $`a`$ small enough to make $`H<(\ln2)/8`$. As $`h\le\delta\ln\ln n/\ln n`$, bound (7) gives $`d\ln n/n\le C_1\delta`$ for an absolute constant $`C_1`$; indeed $`\ln(1/h)\ge(1-o(1))\ln\ln n`$. Decrease $`\delta`$ until $`d\ln n/n<(\ln2)/8`$. Every base word difference of length $`n`$ lifts by the norm bound, so $`H\le 2h`$ by the finite native atom estimate.

Set $`T_0=\min(T,\lfloor v_n^{-2/3}\rfloor)`$. Then $`T_0\ge(1+\epsilon/2)\ln n`$ for sufficiently large $`n`$. At any stride $`1\le k\le T_0`$, take
```math
                    j=\left\lfloor\frac{n}{8(1+kH)}\right\rfloor .
```
This integer tends to infinity uniformly since $`T_0`$ is polylogarithmic. The ambient-field log norm for a nonzero signed value of width $`j`$ is at most $`d\ln n+jkH<\ln p`$. The shorter partition at $`y^k`$ lifts exactly, so
```math
            I(H_k)\le \frac{nh}{j}\le 16h(1+kH)
                          \le 16h+32\delta^2 .
```
Choose $`\delta`$ still smaller so that this forces $`H_k<(\ln2)/4`$ for all large $`n`$. Now take the norm in $`\mathbb Q(\alpha^k)`$ itself. Its degree is at most $`d`$ and its log measure is $`H_k`$. Thus even the length-$`n`$ log norm is less than $`\ln p`$. The **full** partition at $`y^k`$ lifts, and the same finite estimate at that width gives $`H_k\le 2h`$.

Some prime $`q\gg_\epsilon T_0`$ in $`[1,T_0]`$ does not divide $`d`$. Indeed choose a fixed $`c_\epsilon>0`$ small enough that the sum of $`\ln q`$ over primes in $`[c_\epsilon T_0,T_0]`$ exceeds $`\ln n`$ by the prime number theorem. Apply (4)'s norm construction to this $`q`$ to give $`2h/q\ge\ln M(\gamma)\gg v_n`$. This proves (6) since $`T_0v_n\asymp\min(Tv_n,v_n^{1/3})`$. The estimate still decays with $`n`$, so (6) does not establish (1) at a fixed positive rate.

## Testing a prime stride and its square

Let $`F(s)=s^{3/2}/\sqrt{\ln s}`$ for $`s\ge3`$. For every fixed $`\epsilon,\kappa>0`$ and every sufficiently large prime one has
```math
     \max_{k\in\mathcal J_n}\frac{\ln K_n(y^k)}n
              \gg_{\epsilon,\kappa}\frac{F(\ln\ln n)}{\ln n}
                       \qquad (\mathrm{ord}_p(y)\ge\kappa n).             \tag{8}
```
Here $`\mathcal J_n`$ consists of $`1`$ and $`q,q^2`$ for primes $`q`$ in $`[(\epsilon/2)\ln n,(1+\epsilon)\ln n]`$. All these tests lie in the first $`(1+\epsilon)^2(\ln n)^2`$ strides, and only $`O_\epsilon(\ln n/\ln\ln n)`$ of the strides are tested.

Write $`h`$ for the maximum on the left. Assume $`h\le c_{\epsilon,\kappa}F(\ln\ln n)/\ln n`$ for a small constant. The finite congruence-ideal atom estimate at the **original** mark supplies a nontorsion marked unit with
```math
             H\ll_\kappa h,\qquad
             d\ll_\kappa\frac{nh}{F(\ln(1/h))}.
```
Its hypothesis on the largest atom follows from $`A_n(y)\le\ln K_n(y)`$. Since $`\ln(1/h)\ge(1-o(1))\ln\ln n`$, we may choose the constant so that $`d\ln n/n<(\ln2)/8`$. This sharper degree estimate can also replace the two Fourier bounds in (7), extending (6) to $`\mathrm{ord}_p(y)\ge\kappa n`$ with a constant depending on $`\kappa`$. [Degree and measure bound at each prime, equation (2)](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)

Choose a prime $`q`$ from the stated interval that does not divide $`d`$, by the product argument above. Apply the following two comparisons twice. Suppose a native unit $`z`$ of degree at most $`d`$ and log measure $`H(z)\ll_\kappa h`$ has a known reduction $`w`$, and $`K_n(w^q)\le e^{hn}`$. At width $`j=\lfloor n/(8(1+qH(z)))\rfloor`$, the ambient-field norm bounds lift every signed equality at $`w^q`$. Here $`j\to\infty`$ uniformly since $`q=O_\epsilon(\ln n)`$. Consequently
```math
        I(H(z^q))\le nh/j\ll_\kappa h(1+qh)=o(1),
```
because $`qh^2\ll_{\epsilon,\kappa} F(\ln\ln n)^2/\ln n=o(1)`$. In the smaller field of $`z^q`$ the full width now lifts as well: its log norm bound is at most $`d\ln n+nH(z^q)<\ln p`$. Therefore $`I(H(z^q))\le h`$ and $`H(z^q)\le2h`$ for all large $`n`$. No multiplicative-order condition is needed at this second base.

Use the two comparisons first from $`\alpha`$ to $`\alpha^q`$ and then from $`\alpha^q`$ to $`\alpha^{q^2}`$. This gives $`H_{q^2}\le2h`$. Because $`\gcd(q^2,d)=1`$, the relative norm and Bézout argument at exponent $`q^2`$ yields a nontorsion unit $`\gamma`$ of degree at most $`d`$ with $`\ln M(\gamma)\le H_{q^2}/q^2`$. Thus Dobrowolski forces
```math
      h\gg q^2v_n\gg_\epsilon \frac{(\ln\ln n)^3}{\ln n}.
```
This contradicts the assumed upper bound, since $`F(s)=o(s^3)`$. It proves (8). The explicit rate still tends to zero at large widths.

## Comparing the native labels at the original mark and at one prime stride

Write $`g_n=F(\ln\ln n)/\ln n`$, with $`F`$ as in (8), and $`v_n=(\ln\ln n/\ln n)^3`$. For every fixed $`\epsilon,\kappa>0`$, every sufficiently large prime and every $`\mathrm{ord}_p(y)\ge\kappa n`$ one has simultaneously for $`T\ge(1+\epsilon)\ln n`$
```math
               \max_{1\le k\le T}\frac{\ln K_n(y^k)}n
                          \gg_{\epsilon,\kappa}\min(Tv_n,g_n).            \tag{9}
```
In particular $`T\ge (\ln n)^2/((\ln\ln n)^{3/2}\sqrt{\ln\ln\ln n})`$ suffices for the $`g_n`$ rate. Estimate (8) reaches it using fewer preselected tests when a longer maximum stride is allowed.

Call the maximum $`h`$ and suppose $`h\le\delta g_n`$, where $`\delta>0`$ is a sufficiently small constant depending on $`\kappa`$. Take $`T_0=\min(T,\lfloor g_n/v_n\rfloor)`$. When $`T_0<3\ln n`$, for all sufficiently large $`n`$ this means $`T_0=T`$, and (5) with its all-orders corollary gives $`h\gg_{\epsilon,\kappa}v_n\ln n\gg_{\epsilon,\kappa}T v_n`$. Assume henceforth $`T_0\ge3\ln n`$.

The degree estimate used in (8) gives a nontorsion unit $`\alpha`$ at $`y`$ with $`d=\deg\alpha\ll_\kappa nh/F(\ln(1/h))`$ and $`H\ll_\kappa h`$. In particular $`d<n`$. At any prime stride $`q\le T_0`$ with $`\mathrm{ord}_p(y^q)\ge\kappa n`$ it gives a second nontorsion unit at $`y^q`$ with minimal polynomial $`Q`$, degree $`\ll_\kappa nh/F(\ln(1/h))`$ and log measure $`\ll_\kappa h`$. Let $`U`$ be the minimal polynomial of $`\alpha^q`$. Then $`\deg U\le d`$ and $`\ln M(U)\le qH`$.

If $`U\ne Q`$, their product is monic, integral and squarefree. With $`D=\deg(UQ)`$ the squared Vandermonde determinant and Hadamard's inequality imply
```math
 \begin{aligned}
    2\ln|\mathrm{Res}(U,Q)|
       &\le \ln|\mathrm{disc}(UQ)|
    \\ &\le D\ln D+(2D-2)(\ln M(U)+\ln M(Q)).
 \end{aligned}
```
The first inequality uses the nonzero integral discriminants of the two factors. The first term in the last line is $`O_\kappa(\delta n)`$ since $`F(\ln(1/h))\ge(1-o(1))F(\ln\ln n)`$. The other term divided by $`n`$ is
```math
      O_\kappa\left((T_0+1)\frac{h^2}{F(\ln(1/h))}\right)
             =O_\kappa\left(\frac{\delta^2}{\ln\ln\ln n}\right),
```
using $`T_0\le g_n/v_n`$ and $`F(s)^2=s^3/\ln s`$. Hence $`|\mathrm{Res}(U,Q)|<p`$ for sufficiently small $`\delta`$. Both polynomials vanish at $`y^q`$ after reduction, so $`p`$ divides this nonzero integer. The contradiction gives $`U=Q`$ and $`H_q\ll_\kappa h`$. This comparison is deterministic and applies to every eligible stride in the indicated range.

We can choose a prime $`q\in[T_0/4,T_0]`$ that is coprime to $`d`$ and retains the required order. Write $`t=\mathrm{ord}_p(y)`$. If $`t\ge\kappa nT_0`$ then $`\mathrm{ord}_p(y^q)\ge t/q\ge\kappa n`$, so it suffices to avoid divisors of $`d`$. Otherwise $`\ln(dt)\le(2+o(1))\ln n`$, because $`T_0`$ is polylogarithmic. The primes in the interval have total logarithmic weight $`(3/4+o(1))T_0>(2+o(1))\ln n`$. At least one divides neither $`d`$ nor $`t`$; this one has $`\mathrm{ord}_p(y^q)=t`$. In the first case the same total exceeds $`\ln d`$ and gives the required choice.

For that prime stride the relative norm again yields $`\ln M(\gamma)\le H_q/q\ll_\kappa h/q`$ with $`\deg\gamma\le n`$. Dobrowolski's lower bound forces $`h\gg_\kappa qv_n\gg_\kappa T_0v_n`$. Together with the case $`h>\delta g_n`$ this proves (9).
