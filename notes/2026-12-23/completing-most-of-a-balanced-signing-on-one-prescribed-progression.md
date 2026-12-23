# Completing most of a balanced signing on one prescribed progression

Prescribe independent fair signs at every interior site except every $q$-th one. Can the remaining signs make both their sum and their weighted sum vanish? There is an exponential dichotomy. If uniform growth fails, for every fixed $q$ even a **single** multiplier allows completion of all but an exponentially small fraction of prescriptions at the widths below. If growth holds, for every sufficiently large fixed $q$ only an exponentially small fraction can be completed, at every multiplier.

This gives a test at probability $1/2$. It also replaces the probability test by the search for **one** uncompletable signing of small Fourier norm. The completion uses no zeros.

## The prime experiment

Let $p$ have $n$ bits and take $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Fix an integer $q\ge2$. For an integer $n-\lfloor\ln n\rfloor\le m\le n$ put

~~~math
       L=\lfloor\ln n\rfloor,\quad
       I=\{L\le i\lt m-L:q\nmid i\},\quad
                  M=\{0,\ldots,m-1\}\setminus I .
~~~

Give each site of $I$ a sign independently and uniformly. A completion puts signs $\pm1$ at all sites of $M$ so that, for the resulting word,

~~~math
        \sum_{i\lt m}\epsilon_i=0\quad\text{in }\mathbb Z,\qquad
                      \sum_{i\lt m}\epsilon_i x^i=0\quad\text{in }\mathbb F_p .
                                                                         \tag{1}
~~~

Here and below the full word starts at zero. Use $`P_q(n)`$ for the maximum success probability over $p,x,m$ as above, with an empty maximum zero.

**Theorem.** Write uniform growth for a lower bound $e^{cn}$, with some absolute $c>0$, on the number of binary sums of the first $n$ powers at every sufficiently large $n$-bit prime and every multiplier of order at least $n$.

* Under uniform growth, for all sufficiently large fixed $q$ one has $`P_q(n)\le e^{-c' n}`$ for some $c'>0$ at all sufficiently large $n$.
* Under failure, for every fixed $q$ one has $`P_q(n)\ge1-e^{-c_q n}`$ at all sufficiently large $n$, with $`c_q>0`$. In fact one length $m$ works for a positive proportion of the primes, with a multiplier at each. At those inputs **every** prescription with
  $`\sup_{|z|=1}|\sum_{i\in I}\epsilon_i z^i|\le n^{2/3}`$
  can be completed.

Thus to prove uniform growth it suffices to bound $`P_q(n)`$ by $1/2$ for **one** fixed $q$ at arbitrarily large widths. Equivalently, at one fixed $q$ and arbitrarily large widths, for every allowed $p,x,m$ it suffices to exhibit one prescription satisfying the Fourier bound and admitting no completion.

The logarithmic allowances at the endpoints and in the choice of length can be replaced by **any** integer functions tending to infinity and $o(n)$. Only bounded allowances depending on the chosen algebraic unit are actually needed in the construction. Alternatively one can insist on $m=n$ throughout and take the widths $n=j!$. The length adjustment deals with a necessary parity condition on the full signing.

## The upper bound under growth

Write $A$ for the ordinary binary sumset at all $n$ sites. By the [atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), the maximum probability of a single reading of $n$ independent fair bits is at most $`|A|^{-1/96}`$. The same holds for signs since two is invertible. Adding the missing $`n-|I|`$ signs independently decreases the largest atom by a factor at most $`2^{n-|I|}`$, by fixing one choice of the extra signs. There are at most $`2^{|M|}`$ possible completing readings. Hence

~~~math
           \Pr(\text{completion})\le
                  2^{\,|M|+n-|I|}|A|^{-1/96}
                      \le 2^{2n/q+O(\ln n)} |A|^{-1/96}.              \tag{2}
~~~

Under growth choose $`2\ln2/q<c/96`$. This proves the first assertion. A random prescription satisfies the Fourier bound with probability tending to one by Hoeffding at an equally spaced grid of $n^3$ points and a union bound. The angular derivative has modulus at most $n^2$ by the triangle inequality, so the grid error is $O(1/n)$. Thus a qualifying uncompletable prescription exists at each of these inputs.

## A fixed unit and the parity condition

If uniform growth fails, choose a nontorsion unit $\theta$ with $\beta=\theta^q$ satisfying

~~~math
          \mathbb Q(\theta)=\mathbb Q(\beta),\qquad
          q\ln M(\theta)\le1/400 .
~~~

This follows from the [least-degree argument](../2026-12-21/one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width) and the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit). We prove (1) as an exact equality at $\theta$.

In the product of the field and the integers set

~~~math
 \begin{aligned}
       g_i&=(\theta^i,1),\qquad
            \Gamma=\sum_{i\ge0}\mathbb Z g_i,\qquad
            \Gamma_q=\sum_{j\ge0}\mathbb Z g_{qj},
       \\ G&=\Gamma/\Gamma_q .
 \end{aligned}
~~~

For a unit $\alpha$ the group generated by $(\alpha^i,1)$ is precisely

~~~math
         \{(z,k): z\in\mathbb Z[\alpha],\quad
                             z-k\in(\alpha-1)\mathbb Z[\alpha]\}.
~~~

Indeed the polynomial of a reading minus its value at one is divisible by $X-1$, and the converse follows by adding a constant to a multiple of $X-1$. Thus $G$ is finite by the field equality. The map $(z,k)\mapsto(\theta z,k)$ is an automorphism of $\Gamma$, and its $q$-th power preserves $`\Gamma_q`$ in both directions. In particular $`g_i\bmod\Gamma_q`$ is periodic in $i$ with period a multiple of $q$.

For an exact balanced zero signing at $\theta$ a necessary condition is

~~~math
                          \sum_{i\lt m} g_i\in 2\Gamma .                  \tag{3}
~~~

It suffices to take $m$ a multiple of twice the period of $`g_i\bmod2\Gamma`$. Such a length is available in the prescribed interval for all large $n$ and $m=n$ works eventually at factorial widths. This agrees with the [parity test for balanced signings](../2026-12-22/balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#the-pointwise-theorem).

## Fixing the ends and filling the progression

Put $N=\lceil m/q\rceil$, $`S_0=\sum_{j<N}g_{qj}`$. The [central box (6)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md#the-exact-central-box) at $\beta$ gives some $\rho>0$ such that for all large $N$ every target $(z,k)$ in $`S_0+2\Gamma_q`$ is a signed reading on this progression if

~~~math
    |k|\le\rho N,\qquad |\sigma z|\le\rho
       \begin{cases}
           1&|\sigma\beta|<1,
           \\ N&|\sigma\beta|=1,
           \\ |\sigma\beta|^N&|\sigma\beta|>1.
       \end{cases}                                                    \tag{4}
~~~

Indeed apply the compatible binary count theorem to $`((z,k)+S_0)/2`$ and replace each bit by twice the bit minus one. In particular there exists a fixed length $T$ with an exact balanced zero signing of the $T$ powers of $\beta$. Take $T$ sufficiently large and a multiple of twice the period of $(\beta^j,1)$ modulo $`2\Gamma_q`$ and use (4).

Leave the progression free. In each of the other residue classes modulo $q$, sign the unprescribed sites at each end in complete blocks of $T$ sites starting from that end, using this zero signing in increasing order within each block. Their joint contributions in $\Gamma$ vanish exactly. Any unused end sites may be given sign $+1$ and are at distance at least $L-q(T+1)$ from the outer end. In particular only boundedly many unprescribed sites outside the progression contribute to this initial sum.

Reserve a **fixed** number of sign changes in the complete blocks of the low end to correct the class in $G$. Here are the details. In each residue $1,\ldots,q-1$, the initial low-end pattern is periodic with period $qT$ in the site index. For every desired class $`g_i\bmod\Gamma_q`$ with $q\nmid i$ we have arbitrarily many occurrences with the same initial sign by taking a common period with the quotient. The resulting signed classes generate $G$ since the progression represents zero there. In a finite group nonnegative sums of generators suffice. Thus we may choose a finite reserve of positions whose signed subset sums cover $G$. Move the whole reserve forward by a sufficiently large multiple of the common period, so twice the sum of the contracting moduli on that reserve is less than $\rho/4$ at each contracting embedding. These fixed positions are inside the complete low-end blocks for all sufficiently large $L$.

Let $Y$ be the total outside the progression after the initial assignments, including the prescription. By (3), $`(Y+S_0)/2`$ belongs to $\Gamma$. Flip a subset of the reserve representing its class in $G$. For the changed sum $Y'$ we then have

~~~math
                             -Y'\in S_0+2\Gamma_q .
~~~

All powers outside the progression contributing to $Y$ are at distance at least $L-q(T+1)$ from either outer end. Geometric summation makes their contracting moduli and their expanding moduli divided by $`|\sigma\beta|^N`$ arbitrarily small as $L$ grows. The fixed flips have the required small contracting moduli and bounded expanding moduli. At neutral embeddings and in the count coordinate, the unprescribed sites and flips contribute only $`O_{\theta,q}(1)`$ after the zero blocks are removed. Hence (4) applies to $-Y'$ whenever

~~~math
     \left|\sum_{i\in I}\epsilon_i\right|\le\rho N/2,\qquad
     \left|\sum_{i\in I}\epsilon_i\nu^i\right|\le\rho N/2
                      \quad\text{at every neutral conjugate }\nu
                              \text{ of }\theta .                    \tag{5}
~~~

This proves the asserted deterministic completion, since $n^{2/3}=o(N)$ at fixed $q$. For random signs (5) fails with probability at most $`e^{-c_q n}`$ eventually, by Hoeffding for the real and imaginary parts at this fixed finite list. The [dyadic prime estimate](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) gives the required positive proportion of eligible reductions at every sufficiently large $n$. Equality transfers directly. The same argument works for any fixed finite list of strides at once, with one choice of $\theta,p,x,m$, by taking the initial measure small enough and choosing a unit of least degree below that cutoff.

## A single Abel value

At fixed $p,x,m$ denote the success probability by $`P_q(p,x,m)`$. Define the rational numbers

~~~math
        a_n=\max_{p,x,m}\sum_{q=2}^{n}2^{1-q}P_q(p,x,m).
~~~

The weights sum to one in the infinite series. The common-input assertion for finite lists implies $`a_n\to1`$ under failure, by fixing the list first and then making the omitted weight small. Under uniform growth, (2) at just one large fixed $q$ gives $`\limsup a_n<1`$. Consequently

~~~math
       \boxed{\displaystyle
          \liminf_{r\uparrow1}(1-r)\sum_{n\ge2} r^{n-2} a_n<1
                 \quad\Longleftrightarrow\quad
                         \text{uniform exponential growth}.}        \tag{6}
~~~

Take empty maxima as zero. The same proof allows any fixed strictly positive probability weights on the strides. Establishing a strict saving in (6), or a probability bound of $1/2$ at a single fixed stride, remains open.
