# Merging same-side slots and testing the multiplicities modulo an integer

The [same-side repeat test](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-equivalent-to-uniform-growth) compares a count with two equal slots on the left to a count with one equal slot on each side. We give a strict improvement over the Cauchy bound. At a fixed fraction of the factorial crossing the saving in the logarithm is at least $(\ln 2-o(1))d/q$ for the **square** of the comparison, where $d$ is the degree of the lifted unit. Requiring many repetitions at once multiplies the saving.

The argument also tests arbitrary linear congruences on the two multiplicity tables. The loss comes from choosing a root of unity at each of many independent positions. The first estimate uses just finite sums. A sharper estimate uses the empirical phase distribution.

## The finite inequality

Let $p$ be prime and take $m$ group elements $g_i$ in the prime cycle, indexed by $0\le i<m$. Take two independent ordered lists of $j$ independent uniform positions. Call equality of the sums of their group elements a return, of probability $M_j$, and write $L_i,R_i$ for the left and right multiplicities. Fix $k\ge2$ coprime to $p$. In the left list require each of $s$ prescribed disjoint groups of $k$ slots to have a common index within that group, allowing different groups to use the same index. Take $1\le s\le j/k$ and write $l=j-s(k-1)$.

Let $K$ be any subgroup of the coordinatewise $k$-th roots of unity on these $m$ sites. Write

~~~math
       K^\perp=\{a\in(\mathbb Z/k\mathbb Z)^m:
                         \prod_i\epsilon_i^{a_i}=1\ \ (\epsilon\in K)\}.
~~~

Fix a coset $b+K^\perp$. Let $N$ be the joint probability of the return, the slot requirements, and $L-R\bmod k$ belonging to this coset. Set

~~~math
    U=\frac{m^{s(k-1)}N}{\sqrt{M_jM_l}},\qquad
    P_h=\mathbb E_{\epsilon\in K}
              \left|m^{-1}\sum_i\epsilon_i\right|^{2h}.
~~~

Here and below use the uniform law on $K$. The factor $m^{s(k-1)}$ divides out the unconditioned probability of the slot requirements. For any integer $0\le h\le j-s$,

~~~math
      \boxed{\displaystyle
             U^2\le\left(\frac{P_h M_{j-h}}{M_j}\right)^{s/(j-h)}.}   \tag{1}
~~~

The bound at $h=0$ is one. For $k=2,s=1$ without a congruence restriction, $U^2$ is precisely $b_j^2 M_j/M_{j-1}$ with $b_j=m\Pr(\text{first two left indices agree}\mid\text{return})$. The opposite-side probability is $M_{j-1}/(m M_j)$ by cancellation.

For a quantitative parameter take a random subset $B$ on which the coordinates of a uniform element of $K$ are independent uniform $k$-th roots, for every realization of $B$. The subset is drawn independently of that element. Suppose every site has the same inclusion probability $D/m$. For $D>0$ and integer $h\ge1$ we have

~~~math
                  P_h\le 4(4/D)^h h! .                               \tag{2}
~~~

In particular for absolute $c,C>0$,

~~~math
    \boxed{\displaystyle
    D M_j^{1/j}\ge C\quad\Longrightarrow\quad
        U^2\le\exp\left(-cs\min\left(1,\frac{D M_j^{1/j}}j\right)\right).}
                                                                         \tag{3}
~~~

### Proof by averaging over roots of unity

Use independent uniform $\xi$ modulo $p$ and $\epsilon\in K$. Put $z_i=e^{2\pi\mathrm i\xi g_i/p}$ and define

~~~math
      W=m^{-1}\sum_i \epsilon_i z_i,\qquad
      V_k=m^{-1}\sum_i z_i^k,\qquad Y=|W|^2,\qquad X=|V_k|^2.
~~~

Then $\mathbb E X^a=M_a$ for nonnegative integers $a$ since multiplication by $k$ permutes the frequencies. Also $\mathbb E Y^a\le M_a$ by expansion, with equality if every length-$`a`$ return has multiplicity difference in $K^\perp$. Averaging the character of the coset constraint gives

~~~math
    m^{s(k-1)}N
         =\mathbb E\left[\left(\prod_i\epsilon_i^{-b_i}\right)
                           V_k^s W^{j-ks}\overline W^j\right].
~~~

A merged group contributes $V_k$ because $\epsilon_i^k=1$. Cauchy on the absolute integrand, taking out $Y^{l/2}$, gives

~~~math
       U^2\le\frac{\mathbb E X^sY^{j-s}}{M_j}
          =\int \left(\frac{Y^j}{M_j}\right)^{1-s/j}
                   \left(\frac{X^j}{M_j}\right)^{s/j}.              \tag{4}
~~~

The integral uses the joint uniform law. At each $\xi$, expanding $Y^h$ and taking absolute values after averaging in $\epsilon$ gives $\mathbb E_\epsilon Y^h\le P_h$. Interpolate $\mathbb E_\epsilon Y^{j-s}$ between moments $h$ and $j$, with weight $s/(j-h)$ on the former. Since $X$ is independent of the choice of $\epsilon$, Hölder in $\xi$ now gives

~~~math
       \mathbb E X^s Y^{j-s}
          \le (P_h M_{j-h})^{s/(j-h)}
                            (\mathbb E Y^j)^{1-s/(j-h)}.
~~~

This includes $h=j-s$ directly and proves (1).

For (2) let $a_i$ be the real or imaginary part of $\epsilon_i$. On every allowed $B$ we have $\mathbb E_\epsilon\exp(t\sum_{i\in B}a_i-t^2|B|/2)\le1$ by independence and the centered bounded-variable estimate. Average over $B$ and use Jensen in $B$ to replace each inclusion indicator in the exponent by $D/m$. Optimizing $t$ for each sign and each component gives

~~~math
        \Pr\left(\left|m^{-1}\sum_i\epsilon_i\right|\ge y\right)
                                     \le4 e^{-Dy^2/4}.
~~~

Integrate to get (2). Log convexity gives $M_{j-h}/M_j\le M_j^{-h/j}$. In (1) take $h=\min(\lfloor j/2\rfloor,\lfloor D M_j^{1/j}/64\rfloor)$, which is at most $j-s$. Under the hypothesis in (3) with $C=128$ we have $h\ge1$ and $(P_h M_{j-h})/M_j\le4\cdot16^{-h}$. This proves (3).

## The sharper rate at a fraction of the crossing

Now let $p$ be an $n$-bit prime, $x$ of order at least $n$, $m=\lfloor n/2\rfloor$ and $g_i=x^i$. Define

~~~math
         q=\min\{a\ge1:(2a)^{2a}M_a\ge(2a)!\},\qquad
             M_{m4^{\lfloor\sqrt m\rfloor}}\ge2^{-m/2},
~~~

where the second condition selects the retained inputs. Along any retained sequence with $n\to\infty$ and $q/m\to0$ take $j/q\to\theta$ for fixed $0<\theta<1$ and fix $k\ge2$. The group $K$, coset, distribution of $B$ and number of merged groups may vary. Then

~~~math
     \boxed{\displaystyle
      D\to\infty,\quad sD=o(j^2)\quad\Longrightarrow\quad
         U^2\le\exp\left(-(\theta\ln k-o(1))\frac{sD}j\right).}        \tag{5}
~~~

The free subsets are as in (2). The estimate uses only the prescribed fraction $\theta$ and the number of independent coordinates, with no restriction on the geometry of $B$.

For the application **without any congruence condition**, take the [unit supplied by the retained test](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime), with degree $d$ and log measure $H$. Then

~~~math
             \boxed{\displaystyle U^2\le
                       \exp\big(-(\ln k-o(1))sd/q\big).}             \tag{6}
~~~

Indeed [the estimates at this width](from-additive-returns-to-few-conjugates-or-overlap.md#at-the-length-in-the-integer-test) give $d\ll\sqrt m$, $H\to0$, $q\sim mH/2$ and $H\gg1/\ln^3(2m)$. All returns through length $m$ [lift to the unit](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#the-tauberian-step-at-a-specified-coefficient). Use as $K$ the characters of the additive group $\mathbb Z[\alpha]/k\mathbb Z[\alpha]$ evaluated on the powers of this unit $\alpha$. Every returning difference belongs to $K^\perp$, so choose the zero coset. Every block of $d$ consecutive powers is a basis over $\mathbb Z$, since multiplication by the unit is invertible on this order. Its coordinates are therefore independent uniform $k$-th roots under these characters, even for composite $k$. Divide the sites into $\lceil m/d\rceil$ consecutive blocks of length at most $d$ and choose one uniformly. This gives $D=m/\lceil m/d\rceil\sim d=o(j)$, as required.

For $k=2$ a second application uses **independent signs on every site**, $D=m$. The coset now prescribes the parity of each multiplicity difference. At $s=1$, (5) gives a loss of at least $(\ln2-o(1))m/q$ in the log of the squared comparison for each prescribed pattern. This uses $m=o(j^2)$. The loss for the unconstrained count in (6) is smaller.

### The two measures in the comparison

In (4) call the measures of densities $Y^j/M_j$ and $X^j/M_j$ respectively $\mu$ and $\nu$. The first has mass at most one and the second has mass one. Under $\nu$ the roots of unity are still uniform on $K$ and independent of $\xi$.

For every fixed weak neighborhood of $\theta\delta_1+(1-\theta)\mathrm{Haar}$ on the circle, the empirical law of the $\epsilon_i z_i$ after rotation by $\overline W/|W|$ lies outside this neighborhood with $\mu$-mass at most $e^{-c mH}$ for some $c>0$. We include the uniformity argument because $K$ may be large, and $\mu$ need not have mass close to one.

Fix any deterministic pattern $\epsilon$ and keep the normalization $M_j$ of the **untwisted** lists. Write $M=mH$. By the [exponential bound (4)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-for-the-exponential-moment-and-a-matching-count), $\Pr_\xi(|W|\ge v)\le\exp(-vM+o(M))$ uniformly in the pattern at each fixed $0<v<1$. Use a grid of $m$ angular directions, with $\ln m=o(M)$. By the [moment estimate (10)](the-phases-at-a-fraction-of-the-factorial-crossing.md#the-return-probabilities-and-the-crossing), $\ln M_j=(\theta\ln\theta-\theta)M+o(M)$. Partition $[0,1]$ on a sufficiently fine fixed mesh. Since $v\mapsto\theta\ln v-v$ has a unique maximum at $\theta$, the normalized mass outside each fixed window about $\theta$ is exponentially small.

If the asserted empirical-law estimate failed, on a subsequence there would be deterministic patterns with exceptional mass $e^{-o(M)}$ or larger. Shrink the window sufficiently slowly so that the exceptional mass inside it is still $e^{-o(M)}$ or larger. Dividing by the largest density there gives uniform frequency probability at least $\exp(-\theta M-o(M))$. Restrict the direction of $W$ to the most frequent arc in the same grid. This costs at most a factor $m$, and replacing the direction by the arc midpoint changes all phases by $o(1)$. The [inverse assertion (3)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-statement-independent-of-minimization) applied to these prescribed rotations gives a contradiction. Thus the estimate is uniform in deterministic patterns and survives averaging over $K$.

### Counting roots in one arc

For fixed $0<\eta<\theta/4$, take a small arc radius $a>0$ in turns with $4ka<\eta$. Use a fixed finite grid of centers $c$ such that every circle point is within $a/2$ of a center. Let $E$ require some center with both properties below.

* At least $(\theta-\eta)m$ of the $\epsilon_i z_i$ lie within $a$ of $c$.
* At most $(\theta+\eta)m$ of the $z_i^k$ lie within $ka$ of $c^k$.

Here centers are viewed as complex units. We have $\mu(E^c)\le e^{-c_\eta j}$. Indeed a small enough weak neighborhood after rotation guarantees the first lower bound by counting within $a/2$ of one. The second count is bounded above by counting the rotated $k$-th powers in the closed arc of radius $2ka$ around one. Their limiting measure is again $\theta\delta_1+(1-\theta)\mathrm{Haar}$, and the arc has length $4ka<\eta$. We used $(\epsilon_i z_i)^k=z_i^k$.

Fix $\xi$ and a center. The sites in the second arc form a deterministic set $I$ containing all possible sites in the first. At each $i\in I$ at most one value of $\epsilon_i$ brings $\epsilon_i z_i$ into the first arc because $2a<1/k$. Specify this value, taking an arbitrary value if there is none. Thus $E$ for this center requires matching the specified pattern on $I$ with at most $2\eta m$ exceptions, and $(\theta-\eta)m\le|I|\le(\theta+\eta)m$.

Let $N_I$ count mismatches and let $t>0$. Set

~~~math
                 u_t=-\ln\left(\frac{1+(k-1)e^{-t}}{k}\right).
~~~

On the intersection with a random free subset $B$, the expectation in $\epsilon$ of $\exp(u_t|I\cap B|-tN_{I\cap B})$ is one. Jensen in $B$, as in (2), gives
$\mathbb E_\epsilon\exp((D/m)(u_t|I|-tN_I))\le1$.
Consequently, for a constant $C_{\eta,k}$ counting the grid centers,

~~~math
           \nu(E)\le C_{\eta,k}
                 \exp\big(-D((\theta-\eta)u_t-2t\eta)\big).          \tag{7}
~~~

By Hölder separately on $E$ and its complement, (4) now gives

~~~math
               U^2\le \nu(E)^{s/j}
                            +\mu(E^c)^{1-s/j}.                        \tag{8}
~~~

For $D\to\infty$ the second term is negligible even for the logarithmic estimate on scale $sD/j$, since $1-s/j\ge1/2$, $sD=o(j^2)$ and $sD/j\ge1/j$. Divide the logarithm by $sD/j$, take an upper limit for fixed $t,\eta$, then let $\eta\downarrow0$ and $t\to\infty$. This proves (5) for $D\to\infty$.

## A congruence on ordinary returns

Even without merging any slots we obtain the following restriction on the same sequences. For each fixed $a>0$ there is $c>0$ such that whenever $D\ge a j$,

~~~math
          \Pr(L-R\bmod k\in b+K^\perp\mid\text{return at }j)
                                  \le e^{-c j}.                       \tag{9}
~~~

The statement holds simultaneously over the cosets and subgroups. In particular a family of $\exp(o(j))$ such cosets, even allowing different subgroups, captures only an exponentially small fraction of the returning pairs.

Indeed after imposing the coset constraint the probability divided by $M_j$ is the integral of $Y^j/M_j$ times a character of $K$. It is at most the total mass of $\mu$. Choose $t$ large and $\eta$ small but fixed in (7) so $\nu(E)\le e^{-c_1 j}$ for some $c_1>0$ depending on $a,k,\theta$. We can additionally require on $E$ that $Y\le e^{c_1/2} X$. This costs only exponentially small $\mu$-mass by the same empirical-law estimate, since the normalized first and $k$-th Fourier coefficients after rotation both tend to $\theta>0$. On this smaller event $Y^j\le e^{c_1j/2}X^j$. Thus its $\mu$-mass is at most $e^{-c_1j/2}$, proving (9).

## The cost in the generating function

Let $w_j$ have the normalization of [equation (17)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-sharp-abelian-bound-and-its-converse). The contribution of the same-side comparison is separated from the return ratios by the identity

~~~math
     w_j=\left(\frac jq\right)^2\frac{M_q}{M_{q-1}}
                       \frac{M_{j-1}}{M_j}\,U^2
                          \qquad(k=2,\ s=1).
~~~

Consequently if $D$ freely sampled coordinates are available in the twists that preserve all length-$`j`$ returns, and $D\to\infty$, the last factor has log at most $-(\theta\ln 2-o(1))D/j$. In particular (6) gives an exponential improvement in $d/q$ over the Cauchy factor, uniformly for $j/q$ in a fixed compact subinterval of $(0,1)$ by subsequence extraction. For $s$ proportional to $j$, (6) gives a loss exponential in $d$.

These improvements still allow $U$ to tend to one for a single merger when $d/q\to0$. A uniform positive saving on a positive fraction of the list lengths in (17) remains open.

There is also a single finite criterion using just binary linear algebra after enumerating the returns. Use $j=\lfloor q/2\rfloor$ and $k=2$. Let $K$ be the full group of sign patterns annihilating the multiplicity differences of all returning pairs of length $j$ modulo two. Define $D_j$ to be the largest $D$ obtainable in (2) for this $K$. It is a finite linear program over the subsets on which the pattern coordinates are independent. Independence is tested by the rank of the corresponding columns of a basis matrix for the binary space of patterns.

Uniform exponential growth is equivalent to an absolute positive lower bound at all sufficiently large retained inputs for

~~~math
                              \frac qm+\frac{D_j}{q}.                  \tag{10}
~~~

Under uniform growth $q/m$ is bounded below by the [dissociated size bound](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset), since the first half has exponential binary support as well. Under failure there is a [retained sequence](the-phases-at-a-fraction-of-the-factorial-crossing.md#attaining-the-limiting-coefficients) with $q/m\to0$. On it the zero coset has conditional probability one by construction, so (9) forces $D_j=o(q)$. The same conclusion follows already from (3) with $s=1$ and saturation of the repeat bound, since $M_j\ge M_q\ge e^{-2q}$. This criterion leaves open a uniform lower bound in (10).
