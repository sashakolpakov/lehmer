# How many prime-cycle multipliers one fair reversal collision can retain

Let $x\in\mathbb F_p^\times$, $n<p$, and let $E=\log|S_n(x)|$, where $S_n(x)$ is the set of ordinary subset sums of $1,x,\ldots,x^{n-1}$. Take two independent fair binary words on these same $n$ sites, write $F$ for their difference and put $`F^*(T)=T^{n-1}F(1/T)`$. All polynomial operations below take place in characteristic $p$.

Consider any sequence with $n\to\infty$, $\mathop{\rm ord}(x)>n$ and $E=o(n)$. With probability at least $\exp[-C E]$ one has simultaneously

```math
 \begin{gathered}
       F(0)\ne0,\qquad (T-x)(T-x^{-1})\mid G,\qquad G=\gcd(F,F^*),
       \\ \deg G\le C\left[\frac{E}{\log(n/E)}+\sqrt n+\frac nE\right],
       \\ \sum_{z:\,\mathop{\rm ord}(z)>\lceil E\rceil}v_z(G)
           \le C\left[\frac{E}{\log(n/E)}+\frac nE\right].                 \tag{1}
 \end{gathered}
```

The sums and degrees count roots in the algebraic closure, with multiplicities. The constant is absolute. The term involving $\sqrt n$ accounts for shifts that are congruent modulo small multiplicative orders. At the natural width $n=\lfloor\log_2p\rfloor$ the established lower bound $E\gg n(\log\log n/\log n)^3$ for a high-order mark makes both degree bounds $O(E/\log(n/E))$. The proof of (1) itself needs no algebraic lift to characteristic zero. [Every-mark bound and its high-order hypotheses](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

## Four independent tests against one list of roots

For an integer $g=o(n)$ with $1\le g<\mathop{\rm ord}(x)$, take $b=\lfloor(n-5g)/5\rfloor$. The proof will use $g=\lceil E\rceil$. Since the $n$ singleton sums are distinct, $E\ge\log n$. Take five independent ordinary signed differences $A,D_1,\ldots,D_4$ each of width $b$. Require each to vanish at both $x$ and $x^{-1}$. A binary mask has at most $e^{2E}$ possible ordered endpoint pairs there, since reversal makes $|S_b(x^{-1})|=|S_b(x)|\le|S_n(x)|$. Cauchy–Schwarz gives probability at least $e^{-2E}$ for this joint collision of each pair. The product event has probability at least $e^{-10E}$. Condition on it. Each block is zero with probability at most $2^{-b}e^{2E}=o(1)$.

Fix a nonzero first block $A$. A degree-$`t`$ divisor $W$ over the algebraic closure with nonzero constant coefficient can be chosen from its roots, with multiplicities, in at most $\binom bt$ ways. For **each** such choice the unconditional probability that an ordinary difference $D$ of width $b$ is divisible by $W$ is at most

```math
          \left(4^{-B}\binom{2B}{B}\right)^t
             \le (1+B)^{-t/2}\le(t/b)^{t/2},\qquad B=\lfloor b/t\rfloor.  \tag{2}
```

To see this, take a finite extension of $\mathbb F_p$ containing the coefficients of $W$ and work in its quotient polynomial ring modulo $W$. The additive group is a finite vector space over $\mathbb F_p$. Any $t$ consecutive powers are independent even over the extension field, since $W(0)\ne0$ and no nonzero polynomial of degree below $t$ is a multiple of $W$. The phases of a uniform additive character on these sites are independent and uniform in the $`p`$th roots of unity. Fourier inversion for an independent difference gives a product of squared absolute cosines. Discard the incomplete block and apply Hölder over the $B$ consecutive blocks of $t$ sites. Each single-coordinate $`2B`$th absolute cosine moment averaged over $\mathbb F_p$ is $4^{-B}\binom{2B}{B}$ since $B<p$. The middle binomial bound follows by induction. This proves (2), also for repeated roots and for $W$ outside $\mathbb F_p[T]$.

Conditioning each independent $D_i$ on the joint $x,x^{-1}$ collision costs at most $e^{2E}$ in this bound. If the common gcd of all five blocks has degree at least $t$ away from zero, one degree-$`t`$ submultiset of the roots of $A$ survives all four tests. The conditional probability is at most

```math
       \binom bt e^{8E}(t/b)^{2t}
                      \le e^{8E}(\mathrm e t/b)^t .                         \tag{3}
```

Take $t=\lceil40 E/\log(n/E)\rceil$. Here $t=o(b)$, and $t\log(b/(\mathrm e t))\ge 15E$ for all sufficiently large members of the sequence, because $b\sim n/5$, $n/E\to\infty$, and $E\ge\log n$. Thus with conditional probability $1-o(1)$ the common gcd has degree less than $t$ away from zero, and the first and last blocks among the four tests are both nonzero. Translate $A$ left to put its first nonzero digit at site zero. Conditional and unconditional subprobabilities for the translated first block are dominated by $b$ times the corresponding ordinary subprobabilities on nonzero blocks, since each translated block has at most $b$ preimages, all of identical digit probabilities. All nonzero root valuations are preserved. This change will ensure $F(0)\ne0$ at a cost of at most a factor $b$.

## The cost of packing the tests into one fair pair

Put each signed $D_i$ in its own slot of length $b+g$, translating it by an independent amount uniform in $`\{0,\ldots,g\}`$ from the start of that slot. Call the sum of the four shifted blocks $B_0$. The first and last slots carry nonzero digits, so the span of $B_0$ exceeds $b$, whereas the span of $A$ is less than $b$. After the internal shifts choose a further independent uniform $u$ in the same range and put $F=A+T^{b+u}B_0$. This arrangement fits in width $n$. For every fixed choice of shifts the ordinary width-$`n`$ law prescribes exactly $n-5b\le5g+4$ zero digits in the unused positions, an event of probability $2^{-(n-5b)}$. On all five occupied blocks the digits keep their ordinary product law. Vanishing of the five blocks at $x,x^{-1}$ forces vanishing of the packed word at both.

Write $v_z$ for vanishing multiplicity at a nonzero algebraic root $z$. For each root of $A$ set $m_z=\min(v_z(A),v_z(D_1),\ldots,v_z(D_4))$, allowing $v_z(0)=+\infty$. Conditional on the fixed blocks, consider the excess of $\min(v_z(A),v_z(B_0))$ above $m_z$. When $v_z(A)=m_z$ it vanishes. Otherwise expose all internal shifts except that of a block having valuation exactly $m_z$. Divide the full sum by $(T-z)^{m_z}$, valid over the algebraic closure. At $z$ its value is now a fixed scalar plus a nonzero scalar times $z^j$ for that last shift $j$, up to its fixed slot offset. If the possible value zero is attained, it prescribes one residue class modulo $q=\mathop{\rm ord}(z)$. For $q>g$ it prescribes at most one shift and the expected excess is at most $v_z(A)/(g+1)$. Summing over these roots gives at most $b/(g+1)$.

For all orders, the chance of even a simple excess is at most $1/q+1/(g+1)$. Within its possible class modulo $q$ the derivative of the divided polynomial at $z$ is affine in $j$ with nonzero slope, because the shift contributes $jz^{j-1}$ times the nonzero value. Thus it can have a further zero derivative for at most one $j$ in our interval because the integers $0,\ldots,g$ are distinct modulo $p$. Higher excess is at most $v_z(A)$, contributing at most $v_z(A)/(g+1)$ in expectation. For any set $Z$ of at most $2n$ distinct nonzero roots in the algebraic closure,

```math
           \sum_{z\in Z}\frac1{\mathop{\rm ord}(z)}
                   \le Y+2n/Y\qquad(Y\ge1).                                \tag{4}
```

Indeed there are at most $\varphi(q)\le q$ elements of order $q$, and greater orders contribute at most $1/Y$ per root. Taking $Y=\sqrt n$ shows that the total expected excess from this internal packing is $O(\sqrt n+n/(g+1))$ over all $z$.

For the final shift write $`A^\#(T)=A(T^{-1})`$ and form $`C_0=AA^\#-B_0B_0^\#`$. The distinct spans ensure $C_0\ne0$ over $\mathbb F_p$, because the coefficient at the extreme exponent is a product of nonzero signed digits. Clearing a power of $T$ gives degree at most $2n$. Any nonzero common root of $`F,F^*`$ is among its roots, and its gcd multiplicity is at most $v_z(C_0)$. This follows from $`C_0=FF^\#-T^{-b-u}FB_0^\#-T^{b+u}B_0F^\#`$. Consider the positive part of the excess of the gcd multiplicity above $\min(v_z(A),v_z(B_0))$. Dividing by the latter common power gives the same single-residue and derivative test for the final shift. All its high-order expected excesses sum to at most $2n/(g+1)$, using $\sum_zv_z(C_0)\le2n$. All orders together contribute $O(\sqrt n+n/(g+1))$ by (4). This remains valid if the two block gcds before and after combination have different nonreciprocal factors, since the estimates concern only positive excesses.

For fixed successful blocks, Markov's inequality therefore gives at least a fixed positive fraction of all choices of shifts for which both total and high-order degree bounds hold, after adding the inherited degree $t$. The absolute constants in (1) can absorb the fixed factors of Markov's inequality. Averaging those layouts into the actual two-mask product law gives a probability at least $c b^{-1}2^{-(5g+4)}e^{-10E}$. Now set $g=\lceil E\rceil$ and use $\log b\le E$. This proves (1).

A generally valid estimate $E\ge c n$ for all high-order $x$ is still open. The inverse estimate (1) restricts how many roots, counted even with multiplicity over extensions, one observed pair needs to retain if $E=o(n)$.

At width four over $\mathbb F_5$, (2) gives a collision probability at most $9/64$ for every monic quadratic $W$ with nonzero constant coefficient. The exact value is $1/16$ for $T^2+2$ and $9/128$ for $(T-1)^2$. To obtain these values, reduce the sixteen binary words modulo $W$ and sum the squared residue multiplicities, dividing by 256. The first case checks an irreducible factor with its roots in an extension, and the second case checks a repeated root.

## The entire set of compulsory polynomial observations

There is a deterministic comparison at the same original width. Let $K$ be the monic gcd in $\mathbb F_p[T]$ of **all** nonzero signed differences $D$ of width $n$ with $D(x)=D(x^{-1})=0$. Such differences exist when $E=o(n)$ by the bound on the support of the joint binary endpoint. Dividing a signed relation by its initial monomial gives another, so $K(0)\ne0$. Every such collision, including the zero difference, is divisible by $K$. Applying (2) with the full word width and $r=\deg K$ therefore gives

```math
      \frac r2\log(1+\lfloor n/r\rfloor)\le 2E,\qquad
             r\le (4+o(1))\frac{E}{\log(n/E)}.                             \tag{5}
```

For the second estimate, first use the first inequality to get $r=O(E)$ and then $\log(n/r)\ge\log(n/E)-O(1)$. For equality at $x$ alone the same estimate holds with $2+o(1)$ in place of $4+o(1)$. Thus, at the natural high-order prime width, a single fair reversal collision can have total gcd degree of the same order as the upper bound for all compulsory observations. The latter include every marked multiplier whose ordinary word equality is entailed by the original joint equality, and every multiplicity forced across those differences.

There is also a leading-constant version at high-order natural prime widths. Write $h$ for minus the log probability that one ordinary width-$`n`$ difference vanishes at both $x$ and $x^{-1}$. Suppose $h=o(n)$. For each fixed $\varepsilon>0$, with probability at least $\exp[-C_\varepsilon h]$, the difference has nonzero constant coefficient, vanishes at these two marks, and

```math
                 \deg\gcd(F,F^*)\le(2+\varepsilon)
                                          \frac{h}{\log(n/h)}.              \tag{6}
```

The right side compares directly with the deterministic compulsory degree. In (5) one may replace $2E$ in the first inequality by $h$ itself, yielding the upper bound $(2+o(1))h/\log(n/h)$. These are upper bounds on the two degrees. The actual compulsory degree might be much smaller.

For (6), choose a fixed integer $s>2+16/\varepsilon$ independent screens in addition to the first block, restricting first to $0<\varepsilon\le1$. Give every block length $b=\lfloor(n-(s+1)g)/(s+1)\rfloor$ with $g=\lceil h\rceil$. The joint endpoint law on the full word is the convolution of its first $b$-site law and an independent law. Convolution contracts its $\ell^2$ norm. Thus a joint collision at each shorter block has probability at least $e^{-h}$, and the analogue of (3) is

```math
             \binom bt e^{sh}(t/b)^{st/2}
                   \le \exp[sh+t-(s/2-1)t\log(b/t)].
```

At $t=\lceil(2+\varepsilon/2)h/\log(n/h)\rceil$ this tends to zero because $(s/2-1)(2+\varepsilon/2)>s$. In this regime $h\gg n(\log\log n/\log n)^3$ by the all-prime atom estimate for just the $x$ endpoint, so $h/\log(n/h)\to\infty$. Use the same random slots for all $s$ screens and the final shift. The expected excesses are still $O(\sqrt n+n/(g+1))$ because for each root the internal test exposes all except one slot, and the final polynomial $C_0$ still has degree at most $2n$. This excess is $o(h/\log(n/h))$ at the quoted lower bound on $h$. The layout prescribes at most $(s+1)g+s$ zero digits, and the translation cost $b$ has $\log b=o(h)$. The probability of all conditioned collisions is at least $e^{-(s+1)h}$. This proves (6). [All-prime atom bound at order at least the width](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)
