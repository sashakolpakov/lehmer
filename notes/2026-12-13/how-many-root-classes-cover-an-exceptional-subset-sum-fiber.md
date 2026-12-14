# How many root classes cover an exceptional subset-sum fiber

For a binary word $J$ of length $m$, write $W_J(T)=\sum_{i\in J}T^i$. Fix a family $\mathcal F$ of at least three words and an anchor $I\in\mathcal F$. For a monic irreducible noncyclotomic unit polynomial $f$, its class through $I$ is

```math
 C_f(I)=\{J\in\mathcal F : f\mid W_J-W_I\}.
```

Assume that every triple of distinct words containing $I$ agrees modulo some such $f$. Define $\tau$ as the minimum number of the classes $C_f(I)$ needed to cover $\mathcal F$. The irreducible factors of any fixed nonzero difference $W_J-W_I$, after discarding the monomial and cyclotomic factors, already supply one cover. In particular the minimum exists.

Put $F_m=(\ln\ln m/\ln m)^3$. If $|\mathcal F|\ge 2^{m/2}/m^C$ for fixed $C$, then

```math
 \limsup_{m\to\infty}\tau F_m\le \frac49 I_0^{-1}\!\left(\frac{\ln2}{2}\right),
 \qquad I_0(h)=u\,\mathrm{arctanh}(u)-h,\quad u=\sqrt{1-e^{-2h}}.
```

The bound holds for every such family and anchor, including every largest exceptional fiber of the increasing-integer experiment. It removes the factor $\ln m$ in the direct count obtained by factoring a single difference and bounding its measure by $\sqrt m$. [Increasing-integer and prime experiments](the-frequency-of-exceptional-lists-of-increasing-integers.md)

## Extracting simultaneous agreements

For every $1\le t\le\tau$ there are distinct $f_1,\ldots,f_t$ such that

```math
 |C_{f_1}(I)\cap\cdots\cap C_{f_t}(I)|\ge |\mathcal F|/m^t.                 \tag{1}
```

At a stage with $j<t$ chosen classes, select $K\in\mathcal F$ outside their union. At the first stage select $K\ne I$. In all subsequent stages $I$ already belongs to the union. For every word $J$ remaining in the intersection, some allowed irreducible factor of $W_K-W_I$ has $J$ in its class. This follows from the triple condition for distinct $I,J,K$. For $`J\in\{I,K\}`$, the existence of one allowed factor follows by taking any third word in $\mathcal F$. There are fewer than $m$ possible factors, and none has been selected earlier. Retain the class meeting the current intersection in the most words. This loses at most a factor $m$ at each stage and proves (1).

The product of these $t$ irreducibles divides every difference from $I$ in (1). Its log measure is at least $(9/4-o(1))tF_m$ by the degree-$`m`$ lower bound applied separately to each factor. A binary residue class of a monic unit polynomial of log measure $h>0$ has at most $2^m\exp[-m I_0(h)]$ words. Consequently

```math
 I_0\big((9/4-o(1))tF_m\big)
 \le \ln2-m^{-1}\ln|\mathcal F|+m^{-1}t\ln m.                             \tag{2}
```

If $\tau$ exceeded $(4/9)(I_0^{-1}((\ln2)/2)+\epsilon)/F_m$, take $t$ equal to the integer part of this quantity. The last term of (2) tends to zero and strict monotonicity of $I_0$ contradicts (2). The same proof works with $|\mathcal F|\ge\exp[(\ln2-b-o(1))m]$ for any fixed $0<b<\ln2$, replacing $(\ln2)/2$ by $b$ inside $I_0^{-1}$. [Binary residue-class bound and monotonicity](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Asymptotic degree bound](common-roots-of-equal-subset-sums-of-increasing-integers.md#three-subsets-in-a-single-sum-fiber-suffice)

## A prime-field bound according to cover size

Let $p$ be prime and $m=\lceil2\log_2p\rceil$. Give each word $J$ its random label $\sum_{i\in J}v_i$, where the $v_i$ are independent uniform residues. Now take classes through an anchor defined by $W_J(x)=W_I(x)$ in $\mathbb F_p$, using marks $x$ of order at least $m$. If every triple containing $I$ in a largest label fiber agrees at some mark, define $\tau$ by the same minimum-cover rule. For $1\le t=o((\ln m/\ln\ln m)^2)$, the probability of the existence of such a largest fiber and anchor with $\tau\ge t$ is at most

```math
                \exp\big[-(9/8-o(1))t m^2F_m\big].                        \tag{3}
```

The extraction (1) works over the prime field using the roots of $W_K-W_I$. The $t$ selected marks give distinct partitions of the full binary cube. Indeed $K$ lies in the new class and outside each earlier class. Write $U$ for minus the logarithm of the largest fair atom of the joint reading at these marks. If any individual reading has negative log peak above $c m\ln\ln m/\ln m$ for the fixed positive threshold of the lifting theorem, the same bound holds jointly. This is larger than $t m F_m$ by a factor tending to infinity. Otherwise each selected reading has the exact binary partition of a nontorsion monic irreducible unit polynomial of degree at most $m$. The polynomials are distinct since the partitions are distinct. The product estimate in (2) now gives $U\ge(9/4-o(1))tm F_m$ because $tF_m\to0$ and $I_0(h)/h\to1$ as $h\downarrow0$. [Exact lifting in the small-atom-exponent range](../../research/lehmer-mahler-measure/certifying-ordinary-binary-growth-by-digit-tests-on-the-original-powers.md#transferring-digit-tests-at-every-prime)

Set $S=2^m/p$, $L=S/m^t$ and $k=\lfloor\log_2 L\rfloor-2=(1/2-o(1))m$. Every witnessing list has an anchor and $t$ inequivalent marks with at least $L$ words simultaneously in the anchor's label fiber and all its mark classes. From these words one can choose at least $(L/2)^k$ ordered tuples of word differences from $I$ independently over $\mathbb F_p$. This follows because an affine space of dimension $r$ contains at most $2^r$ binary words. Summing over at most $2^m p^t$ choices of an anchor and ordered inequivalent marks, there are at most $(2^m e^{-U})^k$ word tuples for each choice before the labels are drawn. Each independent tuple agrees at the anchor's random label with probability $p^{-k}$. Dividing the expectation by $(L/2)^k$ gives the probability bound $2^m p^t(2m^t e^{-U})^k$. Taking logarithms proves (3).

Even a single mark can contain an entire largest exceptional fiber, as the same-prime rounding construction shows. Formula (3) strengthens the probability estimate for failures requiring multiple marks. A fixed positive quadratic exponent for failures covered by one mark remains open. [Same-prime single-mark construction](the-frequency-of-exceptional-lists-of-increasing-integers.md#a-converse-at-the-very-same-prime-by-rounding-the-powers)

## Testing the original short prefix inside the same prime group

Let $n=\lceil\log_2p\rceil$, set $m=\lfloor\log_2 n\rfloor$ in this section, and use marks of order at least $n$. Draw the $v_i$ independently from $`\{0,\ldots,B-1\}\subset\mathbb F_p`$, with $B=\lfloor2^{m/2}\rfloor$. Use the same prime group for the random labels and geometric readings. A triple passes if its three readings do not all agree at any eligible mark. Write $P_{\rm short}(p)$ for the probability that some largest label fiber contains no passing triple.

Here **every** anchored triple-failing largest fiber satisfies the deterministic cover bound (2) with $|\mathcal F|\ge 2^m/(1+mB)$. Moreover, if $tF_m\to c>0$, then the probability that some anchored triple-failing largest fiber needs at least $t$ marks is bounded above by

```math
               \exp\big[-(\tfrac12 I_0(9c/4)-o(1))m^2\big].               \tag{4}
```

For $c>(4/9)I_0^{-1}((\ln2)/2)$ this event is empty for all sufficiently large primes. The finite test at one prime with one fixed distribution of labels still detects a uniform positive fraction of the original weighted-mask positions.

To see the lifting, every mark used in extraction is a zero modulo $p$ of a nonzero ternary difference $G$ of degree less than $m$. After discarding powers of $T$ and changing sign, $G$ is monic with unit constant term. Factor it over the integers and choose an irreducible factor $f$ reducing to zero at the mark. Its measure is at most $M(G)\le\sqrt m$ by Jensen's inequality and Parseval. For every ternary difference $Q$ with $f\nmid Q$,

```math
        0<|\mathop{\mathrm{Res}}(f,Q)|\le m^{\deg f}M(f)^{m-1}
                                 \le m^{3m/2}\lt p.
```

Thus a ternary difference vanishes at the mark precisely when divisible by $f$. This also proves the uniqueness of the induced partition if there is another choice of factor. A cyclotomic factor $\Phi_s$ would entail $`\mathop{\mathrm{ord}}_p(x)\mid s`$ and $s\le 2\varphi(s)^2\le 2m^2<n$. Here the elementary inequality $s\le2\varphi(s)^2$ follows by multiplying $q^{2-e}/(q-1)^2$ over the prime powers $q^e\parallel s$; only $q=2,e=1$ contributes more than one. Thus the selected factors are noncyclotomic. The extraction and product bounds apply to every eligible nontrivial mark at once. There are at most $m3^m$ candidate irreducible factors by counting all ternary differences. [All-prime lifting for short prefixes](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

For (4), repeat the independent-tuple count with $S=2^m/(1+mB)$ and $k=\lfloor\log_2(S/m^t)\rfloor-2$. The inputs are independent integers in an interval, and $mB<p$, so each system of $k$ independent integer-label equations has probability at most $B^{-k}$ by solving for pivot positions over the rationals. Enumerate the factors in place of marks. If $U=m I_0((9/4-o(1))tF_m)$, the probability is at most

```math
           2^m (m3^m)^t\big(2m^t(1+mB)e^{-U}/B\big)^k.
```

Since $t\ln m=o(m)$ and $k/m\to1/2$, this gives (4). For a single class one can instead use any uniform negative log peak bound $m u_p$ for the eligible geometric readings. Therefore $-m^{-2}\ln P_{\rm short}(p)\ge(1/2-o(1))u_p-O(\ln m/m)$, where $u_p$ denotes the smallest normalized negative log peak at this short width. Enumerating only those factors with an eligible prime-field mark justifies using their prime-field peak bound.

Conversely, suppose an eligible $x$ has support $`A=\{W_J(x):J\subseteq[0,m)\}`$ with $D=|A-A|$ and $16mD\le B$. The same-prime rounding construction supplies $m$ residues $b_i$ modulo $8mD$ such that every ternary equality on the $b_i$ modulo $8mD$ is an equality on the powers at $x$. Choosing the short integer weights $v_i$ congruent to $b_i$ has probability at least $(16mD)^{-m}$. All equalities of label sums in $\mathbb F_p$ are integer equalities because $mB<p$. Under the congruence event, every equal-label pair agrees at $x$. In particular if $\ln|A|=o(m)$ along primes, then $D\le |A|^2$, the size condition holds eventually, and $-m^{-2}\ln P_{\rm short}(p)\to0$ along those primes. [Simultaneous rounding of signed words](the-frequency-of-exceptional-lists-of-increasing-integers.md#a-converse-at-the-very-same-prime-by-rounding-the-powers)

For completeness, let $d_x$ be the largest number of positions with distinct binary sums at $x$. Then $m u_x\ge d_x\ln2$, where $u_x$ is the normalized negative log peak at $x$, by conditioning on the other bits. The lexicographically first representatives of the sums have VC dimension at most $d_x$: if a shattered set carried an equal pair of different binary sums, some representative would contain the lexicographically larger pattern on that set and could be improved by swapping in the other pattern. Hence $|A|\le\sum_{j\le d_x}\binom mj$ by the Sauer bound. Finally, dissociated positions satisfy the weighted cap of one, and any $k$ positions satisfying the cap contribute total weight $(3/2)^k-1$ on the support. These inequalities and the probability bounds give the equivalence of uniform positivity of $-m^{-2}\ln P_{\rm short}(p)$, of $\min_x m^{-1}\ln|A|$, and of the smallest passing weighted-mask fraction. We take $-\ln0=+\infty$. The case in which an entire exceptionally large label fiber agrees at one eligible mark is sufficient for the converse and remains the obstacle to a uniform quadratic estimate.

Equivalently, draw the same short labels and let $R(p)$ be the probability that **there is one eligible $x$ for which every signed equality on the labels holds on the powers**. This is a single containment between two finite sets of ternary vectors. On this event every fiber agrees at that one mark, so $R(p)\le P_{\rm short}(p)$. The rounding event used above already satisfies this stronger containment, giving $R(p)\ge(16mD)^{-m}$ whenever $16mD\le B$. Both directions of the equivalence therefore continue to hold with $R(p)$ alone. In this formulation the open estimate asks directly for $R(p)\le e^{-\delta m^2}$ for fixed $\delta>0$ and all sufficiently large primes.
