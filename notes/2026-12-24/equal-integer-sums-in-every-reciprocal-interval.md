# Equal integer sums in every reciprocal interval

## The counts

Use the [retained inputs and notation](three-factors-inside-the-ordinary-binary-sums.md#a-fourier-bound-at-every-retained-input). Thus $B$ consists of the nonzero ordinary binary readings at $x$ modulo $p$, $`N=|B|`$, $S=\ln(N+1)$ and $g=(\ln p)/S\to\infty$. For every nonzero $t$ consider

~~~math
        D_t=\{a\in\mathbb Z:p/3\lt a\lt p/2,\quad
                              ay=t\bmod p\text{ for some }y\in B\}.
~~~

We may erase any $N^{1-\epsilon}$ members for fixed $\epsilon>0$ before counting. Write $D$ for what remains and $`R_h(D)`$ for the number of ordered tuples of $2h$ **distinct** elements satisfying

~~~math
                   a_1+\cdots+a_h=a_{h+1}+\cdots+a_{2h}
~~~

as ordinary integers. The following bounds hold at **every** retained input, uniformly in $t$ and the erasures.

* Every fixed finite set of distinct lattice points admits at least $N^{1-o(1)}$ pairwise disjoint copies in $D$ under integer affine maps injective on the specified points. In particular $`|D|=N^{1+o(1)}`$.
* For each fixed $h\ge2$,

~~~math
        R_h(D)\ge N^{\lfloor h/2\rfloor-o(1)},\qquad
                        R_2(D)=N^{1+o(1)} .                         \tag{1}
~~~

* For some $`h_0\sim g`$ and all integers $`h_0\le h\le n`$,

~~~math
                    R_h(D)\ge (1-o(1))\frac{|D|^{2h}}{hp}.          \tag{2}
~~~

* Fix a closed interval $I$ of positive length inside $(1/3,1/2)$. Every integer $u$ with $u/(hp)\in I$ has at least

~~~math
                              \frac{N^{h-o(h)}}p                    \tag{3}
~~~

ordered representations by $h$ distinct members of $D$ if $`C_1 g^3\le h\le n`$, for an absolute constant $`C_1`$. Outside a set of primes negligible even among primes admitting an exact minimizer, this holds from some $`h_1\sim 2g`$ through $n$.

Taking $t=1$ and using $`hp|I|>p`$ eventually gives full coverage of the prime cycle by the corresponding number of distinct reciprocals, even after the erasures. Bound (2) exceeds the [integer test threshold](a-uniform-saving-for-reciprocal-relations-without-short-subsum-zeros.md#a-test-with-ordinary-integer-addition) $`|D|^{2h/3}`$ at a growing order. The test needs that threshold at a fixed order. Bound (1) leaves this open.

## Placing a fixed pattern with no wrap

Fix distinct $`v_1,\ldots,v_k\in\mathbb Z^a`$. Take a positive multiple $R$ of four with $R\ge a$. For a sufficiently large fixed integer $M$, the polynomials

~~~math
      L_i(X)=M(1+X+\cdots+X^R)
                   +\sum_{j=1}^a v_{ij}(X^{j-1}-X^R)
~~~

have strictly positive coefficients in all positions. Their common mass is $Q=(R+1)M$. Write $`L=\prod_i L_i`$ and $`P_i=L/L_i`$. The $`P_i`$ have common degree $(k-1)R$ and common mass $Q^{k-1}$, including for $k=1$. Take $z$ from the [three-factor theorem (1)](three-factors-inside-the-ordinary-binary-sums.md#a-fourier-bound-at-every-retained-input) for this list. Thus $`P_i(x)z\in B`$ for all $i$.

Every nonzero fixed integral polynomial $F$ is nonzero at $x$ eventually. Indeed $F(\alpha)\ne0$ since the degree $d$ of the lift tends to infinity, and its log absolute norm is at most $`d\ln\|F\|_1+H\deg F<\ln p`$. Let $`[b]_p`$ denote the representative in $[0,p)$. Put

~~~math
            \lambda=\frac{t}{zL(x)},\qquad
            u_j=[\lambda x^j]_p,\quad 0\le j\le R .
~~~

The vector $`(u_j/p)_{j=0}^R`$ tends in distribution to Haar measure on the torus, uniformly in $t\ne0$. Each fixed nonconstant Fourier character has expectation bounded in modulus by $\Delta$ eventually, by applying the polynomial observation to its frequency vector and using (1) of the three-factor theorem. Trigonometric approximation gives the assertion.

Let $`l_{ij}`$ be the coefficient of $X^j$ in $`L_i`$. There is a fixed open box inside $(0,1)^{R+1}$ on which the linear forms $`\sum_j l_{ij}y_j`$ are distinct and lie in $(1/3,1/2)$. Start with every coordinate $5/(12Q)$, then make a small perturbation outside the finitely many equality hyperplanes. With probability bounded below the vector lands in this box. Then the integers

~~~math
   b_i=\sum_{j=0}^R l_{ij}u_j
       =M\sum_{j=0}^R u_j+\sum_{j=1}^a v_{ij}(u_{j-1}-u_R)
       \equiv \frac{t}{z P_i(x)}\pmod p
~~~

are distinct in $`D_t`$, proving the affine assertion for one copy.

There are at least $N^{1-o(1)}$ successful values of $z$ by the atom bound. Each given integer can occur for at most $k$ such values by the displayed congruence. A greedy packing therefore loses a factor of at most $k^2$, and erasing $N^{1-\epsilon}$ members destroys at most that many packed copies.

## Balanced tuples

Use the pattern $1,2,\ldots,7$ and its disjoint copies. There are balanced identities on four and six distinct positions,

~~~math
                 1+4=2+3,\qquad 1+5+6=2+3+7 .
~~~

For even $h$ use $h/2$ separate copies of the four-term identity. For odd $h\ge3$ use one six-term identity and $(h-3)/2$ four-term identities on separate copies. The affine images preserve these integer equalities. Assign the copies to ordered blocks, obtaining the lower bound in (1). For the upper bound at $h=2$ reduce modulo $p$ and divide by $t$. Distinct entries in the open interval have no opposite pair modulo $p$, so the [four-entry bound](constructing-reciprocal-relations-in-the-binary-set.md#counting-four-entries-in-varying-fields) applies.

For (2) write $`m=|D|`$ and let $`J_h`$ count all balanced solutions including repetitions. Cauchy–Schwarz gives $`J_h\ge m^{2h}/(hp)`$. Put $`F(\theta)=\sum_{a\in D}\exp(2\pi\mathrm i a\theta)`$. For one specified repeated pair the count is at most $`mJ_{h-1}`$, by Fourier integration on $[0,1]$ and $`|F(2\theta)|\le m`$ for a pair on the same side. Interpolating the integrals $`J_l=\int_0^1 |F|^{2l}`$ between $`J_1=m`$ and $`J_h`$ bounds the proportion with repetitions by

~~~math
            2h^2\frac{mJ_{h-1}}{J_h}
              \le 2h^2\left(\frac{hp}{m^h}\right)^{1/(h-1)} .
~~~

Since $\ln m\sim S$ uniformly and $\ln n=o(S)$, one can take $`h_0=\lceil(1+\eta_n)g\rceil`$ with $`\eta_n\downarrow0`$ sufficiently slowly that $`h\ln m-\ln p\ge h\eta_n S/3`$ for all $`h\ge h_0`$ and $`\ln n=o(\eta_n S)`$. This proves (2).

## The reciprocal law at typical primes

For the rest of the proof let $z$ use the single polynomial $1$ in the three-factor theorem. Let $\mu$ be the law of $1/z$ and use $`\widehat\mu(v)=\mathbb E e_p(v/z)`$. At every input we have $`\max_{v\ne0}|\widehat\mu(v)|\le\Delta`$. We first record the stronger estimates used for the typical-prime assertion. Outside at most $`2^n\exp(-\omega_n)`$ primes, with $`\omega_n/\ln n\to\infty`$ and negligible relative to the primes realizing an exact minimizer, there are $k\sim g$ and $E=o(S)$ with $E/\ln n\to\infty$ such that

~~~math
        \sum_v|\widehat\mu(v)|^{2k}\le e^E,\qquad
        \max_{v\ne0}|\widehat\mu(v)|
                           \le \exp(-c_2 S/g)                        \tag{4}
~~~

for an absolute $`c_2>0`$.

Here are details of applying the [prime averaging argument (5)–(6)](covering-the-prime-cycle-by-reciprocals-alone.md#averaging-at-the-original-prime-size). Fix one choice of the three-factor construction for each minimal polynomial. We use two laws upstairs, the reciprocal of the whole product and the reciprocal of the third factor alone. Their denominator log budgets are respectively $`T=\sum_i T_i\sim S`$ and $`T_3\sim S/2`$. In either case, with budget $T'$ the largest atom is at most $\exp(-T'+o(S))$. For the product this uses the ideal divisor estimate in the three-factor proof. The same ideal count as for (2) there bounds the number of collisions of two $l$-term reciprocal sums in the field by $\exp(lT'+o(lS))$, for $l\asymp g$. Multiply by the largest atom to the power $2l$ to bound the collision probability by $\exp(-lT'+o(lS))$.

Write $`P_0=n\ln 2`$. Choose $`l\sim P_0/T'`$ with a sufficiently slowly vanishing relative excess to make that probability at most $`\exp(-P_0)`$. A pair of sums differing upstairs can agree upon reduction at some root at only $O(1)$ primes of this bit length, by the cleared log norm bound $`(2l-1)T'+d\ln(2l)=O(P_0)`$. Thus the sum over primes of the maximum reduced collision probability over roots is $O(1)$ for each law and polynomial. As proved in the cited argument, there are $`\exp(o(ns_j))`$ polynomial labels and at least $`\exp(P_0-o(ns_j))`$ primes admitting an exact minimizer. Take $`E=o(ns_j)`$ sufficiently large compared to both log losses and $\ln n$. Removing primes with either collision probability exceeding $e^E/p$ proves the first part of (4) with $k\sim g$ and the analogous bound for the third-factor law $\nu$ with $`k_3\sim 2g`$.

Finally the reduced product $w$ of the first two factors has largest atom at most $\exp(-S/2+o(S))$, by the same divisor estimate. For $v\ne0$,

~~~math
       |\widehat\mu(v)|^{2k_3}
         \le\mathbb E_w|\widehat\nu(v/w)|^{2k_3}
         \le \exp(-S/2+o(S)+E) .
~~~

This gives (4).

## Integer targets by a localized Fourier integral

Take $`x_0=u/(hp)\in I`$. Let $`a=[t/z]_p`$. Choose a smooth, compactly supported, even probability density $f$ on the line with $`x_0+\mathop{\mathrm{supp}} f\subset(1/3,1/2)`$ for every $`x_0\in I`$. Take it to be the convolution of a smooth nonnegative probability density of sufficiently small support with its reflection, so its Fourier transform is nonnegative. Write $e(v)=\exp(2\pi\mathrm i v)$ and set

~~~math
      \Phi(\xi)=\mathbb E f(a/p-x_0)e(\xi(a/p-x_0)),\qquad
      \widehat f(\xi)=\int_{\mathbb R} f(v)e(\xi v)\,dv .
~~~

Let $\beta=\Delta$ at all inputs, or $`\beta=\exp(-c_2 S/g)`$ when using (4). Uniformly for real $`|\xi|\le p/2`$,

~~~math
               \Phi(\xi)=\widehat f(\xi)+O_f(\beta+p^{-2}).          \tag{5}
~~~

Indeed the periodic extension from $[0,1]$ of $`f(y-x_0)e(\xi(y-x_0))`$ has Fourier coefficients $`e(-j x_0)\widehat f(\xi-j)`$, of uniformly bounded absolute sum by rapid decay. At $a/p$ the terms with $p\nmid j$ have character averages of modulus at most $\beta$, and nonzero multiples of $p$ cost $`O_f(p^{-2})`$. Decrease the absolute constants in the exponents if needed so $p^{-2}\le\beta$.

For each $l=h,h-1,h-2$ we claim

~~~math
        \int_{-p/2}^{p/2}|\Phi(\xi)|^l\,d\xi\ll_f h^{-1/2},
        \qquad
        \int_{-p/2}^{p/2}\Phi(\xi)^h\,d\xi\gg_f h^{-1/2} .           \tag{6}
~~~

On $`|\xi|\le h`$ replacing the powers by $\widehat f(\xi)^l$ costs $`O_f(h^2\beta)=o(h^{-1/2})`$ in the integral, since $h\le n$. The integral of the latter is comparable to $h^{-1/2}$ by the strictly negative second derivative at zero, strict modulus loss away from zero and rapid decay.

For $`h<|\xi|\le p/2`$, the part with $`|\Phi|\le2|\widehat f|`$ contributes $o(h^{-1/2})$ by rapid decay. On the remaining part $`|\Phi|\le C_f\beta`$ by (5). At every input the contribution there is at most $`p(C_f\Delta)^l=o(h^{-1/2})`$ as soon as $`h\ge C_1 g^3`$ with $`C_1`$ sufficiently large. For the typical-prime assertion, orthogonality and positivity give

~~~math
       \int_{-p/2}^{p/2}|\Phi(\xi)|^{2k}\,d\xi
          \le \|f\|_\infty^{2k}\sum_v|\widehat\mu(v)|^{2k}
          \le \|f\|_\infty^{2k}e^E .
~~~

Indeed the integral counts $p$ times the weighted probability of an exact equality of integer sums. Dropping weights at the stated cost and allowing equality modulo $p$ gives the bound. Thus the remaining part contributes at most

~~~math
                 (C_f\beta)^{l-2k}\|f\|_\infty^{2k}e^E
~~~

for $l\ge2k$. This is $o(h^{-1/2})$ for all $`h\ge h_1=2k+2+r`$, with $r=o(g)$ a positive integer satisfying $rS/g\gg E+g+\ln n$ with a sufficiently large constant. Such $r$ exists since $E+g+\ln n=o(S)$. This proves (6) in both ranges.

For $h$ independent draws weighted by $`f(a/p-x_0)`$ the mass at total $u$ is exactly $p^{-1}$ times the second integral in (6), by $`hpx_0=u`$. For $h-1$ or $h-2$ draws the mass at any residual target is at most $`O_f(1/(p\sqrt h))`$ by the first integral, inserting the appropriate phase. Each weighted draw has total mass $`1+O_f(\beta)`$ by (5) and maximum atom $N^{-1+o(1)}$. Conditioning on one erased entry or on two equal entries and summing over their positions therefore costs at most

~~~math
       O_f\left(\frac{(hN^{1-\epsilon}+h^2)N^{-1+o(1)}}{p\sqrt h}\right)
                              =o_f(1/(p\sqrt h)).
~~~

All positive weights are on $`D_t`$. Dividing the remaining mass by the maximum weight of one ordered tuple proves (3).

## How early can the integer test succeed?

Write $`m=|D|`$ and let $b(D)$ be the least $h\ge2$ with $`R_h(D)\ge m^{2h/3}`$. Bound (2) shows this integer exists, with $b(D)\le(1+o(1))g$. At every retained input,

~~~math
                 b(D)\ge (1/2-o(1))g .
~~~

Outside the exceptional primes of the [multiset collision estimate](covering-the-prime-cycle-by-reciprocals-alone.md#a-transition-within-one-summand-for-typical-multisets) we have the stronger bound $b(D)\ge(3/4-o(1))g$. In fact, if $`m\ge c_3N`$ for a fixed $`c_3>0`$, then for each fixed $\delta>0$ at those primes

~~~math
                    3g/4-\delta < b(D)\le\lceil g+\delta\rceil .
~~~

This last case includes a maximizing dilation, even after the allowed erasures.

To prove the lower bounds, take $2\le h\le g$ and reduce a balanced integer solution modulo $p$. Divide by $t$ to get a signed reciprocal relation. No pair or triple vanishes modulo $p$, since the entries are distinct in $(p/3,p/2)$. Separate the tuples according to whether the entire relation holds in the lifted field.

The number that hold in the field is at most $`N^{(1/3-c_4)2h}`$ for an absolute $`c_4>0`$. Indeed, remove vanishing four-term subsums in the field one at a time. Each costs $N^{1+o(1)}$ by the [four-entry count](constructing-reciprocal-relations-in-the-binary-set.md#counting-four-entries-in-varying-fields). A nonempty remainder has length at least five and satisfies the [strict upper bound in the field](a-uniform-saving-for-reciprocal-relations-without-short-subsum-zeros.md#an-exponent-strictly-below-one-third). The possible block placements cost $\exp(O(h\ln(2h)))$ and can be absorbed into the saving. Since $\ln m\sim S$, the total is $o(m^{2h/3})$. For $`(2h-1)T+d\ln(2h)<\ln p`$, with $T=nH+d\ln n\sim S$, every relation holds in the field by the cleared norm bound. This proves the first lower bound.

At the remaining primes after the cited exceptional set is removed, the number of tuples that agree only after reduction is at most $e^{o(S)}N^{2h}/p$, uniformly over $h\le g$. The estimate there counts these pairs on the entire binary set, before choosing $t$ or the erasures. Dividing by the test threshold gives a log ratio at most

~~~math
                  (4h/3-g)S+(2h/3)\ln(N/m)+o(S).
~~~

For $h\le (3/4-\epsilon')g$ with fixed $\epsilon'>0$ this tends uniformly to minus infinity. If $`m\ge c_3N`$, the second term is $O(g)=o(S)$ and the same conclusion holds for $h\le 3g/4-\delta$. Finally at $h=\lceil g+\delta\rceil$ the dense case has $h\ln m-\ln(hp)\ge\delta S-O(g+\ln h)$. The repeated-pair estimate above gives (2) at this specific order, which proves the claimed upper bound.
