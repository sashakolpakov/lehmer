# Recovering the largest power-sum atom from random scalar fibers

Let $p$ be a prime, $m=\lceil2\log_2p\rceil$, and $N=m^2$. Take $p$ large enough that $m\le p-1$. For independent fair bits $\epsilon_i$ put
```math
 W_x=\sum_{i=0}^{m-1}\epsilon_i x^i,\qquad
 \rho=\max_{\substack{x\in\mathbb F_p^\times
                  \\ \mathop{\mathrm{ord}}_p(x)\ge m}}\ \max_{z\in\mathbb F_p}
            \Pr(W_x=z),\qquad E=-\ln\rho .
```

Choose $N$ independent uniform coefficients $v_i$ in $\mathbb F_p$. Group the $2^N$ binary words by the value of $\sum_{i<N}v_i\epsilon_i$. Let $T$ be the probability that some group has at least $2^N/p$ members and that at least nine tenths of its members take the same value of $W_x$ for some eligible $x$. The last $N-m$ bits enter the scalar sum only.

For absolute constants and every sufficiently large prime,
```math
              E-O(1)\ \le\ \frac{-\ln T}{m^2}
                         \ \le\ E+\ln m+O(1).                         \tag{1}
```

Thus the normalized log frequency determines $E/m$ with additive error $O(\ln m/m)$ at each prime. In particular a uniform positive lower bound on $E/m$ is equivalent to $T\le\exp(-c m^3)$ for one fixed $c>0$ at all sufficiently large primes. The lower bound on this frequency exponent established below still depends on $E$. The uniform positive constant remains open. The [test on a largest group of words at the original width](the-frequency-of-exceptional-lists-of-increasing-integers.md#a-converse-at-the-very-same-prime-by-rounding-the-powers) concerns a different random experiment.

## Counting independent equalities

Fix $x,z$ and let $H$ be the words with $W_x=z$. Write $S=2^N/p$ and $\eta=9/10$. We have $|H|\le2^N\rho$. If a group witnesses the event for $x,z$, at least $\eta S$ points of $H$ lie in a single fiber of the scalar sum. Put $k=\lfloor\log_2(\eta S)\rfloor-1$. There are at least $(\eta S/2)^{k+1}$ ordered affinely independent $(k+1)$-tuples in that intersection. After $j$ affinely independent points have been chosen, their affine span contains at most $2^{j-1}$ cube points, by injective projection onto pivot coordinates.

Any fixed such tuple has all its scalar sums equal with probability $p^{-k}$. Its $k$ difference vectors impose $k$ independent equations on $v$. Counting the tuples in expectation, then summing over fewer than $p^2$ choices of $x,z$, gives
```math
 T\ \le\ p^2\,p^{-k}\left(\frac{2^{N+1}\rho}{\eta S}\right)^{k+1}
       =p^3(2\rho/\eta)^{k+1}.
```
Here $k+1=N-\log_2p+O(1)$, and $E\le\ln p$ by averaging. Dividing the logarithm by $N=m^2$ proves the first inequality of (1). This use of the extra bits makes the loss $(\log_2 p)E/N$ bounded even if $E$ is proportional to $m$.

## Perturbing a row that reads one geometric sum

Choose $x,z$ attaining $\rho$. Put $g_i=x^i$ for $i<m$ and $g_i=0$ for the other positions. Let $K=4096$ and put
```math
             D=\left\lfloor\frac{p\rho}{K\sqrt N}\right\rfloor .
```
If $D=0$, the row $v=g$ already gives a group of mass $\rho\ge1/p$ all of whose words read $z$. Hence $T\ge p^{-N}$, which gives $-\ln T/N\le E+\frac12\ln N+\ln K$ in this case.

Suppose $D\ge1$. Take independent uniform integers $e_i\in[-D,D]$ and an independent uniform $t\in\mathbb F_p^\times$. Set $v_i=t g_i+e_i\bmod p$. Around $tz$ take the set $J$ of residues at circular distance at most $10D\sqrt N$ in integer units. It contains at most
```math
                 21D\sqrt N\le 21p\rho/K
```
residues. For a fixed word reading $z$, the integer perturbation $\sum_i e_i\epsilon_i$ has mean zero and variance at most $ND^2$. Its scalar sum lies outside $J$ with probability at most $1/100$ by Chebyshev's inequality. For a word reading $w\ne z$, condition on the entire perturbation. Since $t(w-z)$ is uniform on the nonzero residues, its scalar sum lies in $J$ with probability at most $|J|/(p-1)$.

For the realized row and arc let $L$ be the probability mass of words reading $z$ whose scalar sum lies outside $J$, and $B$ the mass of words reading another value whose scalar sum lies inside $J$. The preceding bounds give
```math
            \mathbb E(L+9B)
              \le \rho/100+9\cdot21p\rho/(K(p-1))<\rho/8.
```
Consequently with probability at least one half, $L+9B\le\rho/4$. Among bins in $J$, those of total mass less than $1/p$ together contain at most $|J|/p<\rho/8$ good mass. Those of good share less than $9/10$ contain at most $9B$ good mass. Together with the words outside $J$ these exclusions consume less than $\rho$ good mass. One bin witnesses the event.

For some fixed $t$, at least half its possible perturbations give a qualifying row. At this $t$ all $(2D+1)^N$ rows are distinct since $2D+1\le p$. They each have probability $p^{-N}$ under the original uniform law. Therefore
```math
           T\ge\tfrac12((2D+1)/p)^N
             \ge\tfrac12(\rho/(K\sqrt N))^N .
```
This proves the other inequality of (1). Both counts apply to any nonempty family of at most $p$ prescribed linear forms on the first $m$ bits. The geometric content enters through the size of their largest atom.

## A deterministic test with the original bits and a smaller cyclic group

Use only the original $m$ bits. For each $k\ge0$ let the check sum be $\sum_{i<m}b_i\epsilon_i$ in the cyclic group of size $q=2^k$, with arbitrary coefficients $b_i$. Let $k_p$ be the smallest $k$ admitting some row and some fiber of at least $2^m/q$ words, at least nine tenths of which give one value at one eligible mark. Then
```math
   \left\lceil\log_2\frac{9}{10\rho}\right\rceil
       \ \le\ k_p\ \le
   \ \left\lceil\log_2\frac{4096\sqrt m}{\rho}\right\rceil .             \tag{2}
```
The same bounds with the largest atom at a single prescribed $x$ hold if every test must use that mark. The lower bound follows immediately since the qualifying fiber contains good mass at least $9/(10q)$.

For the upper bound, take any $q\ge4096\sqrt m/\rho$. Choose a peak pair $x,z$, let $t$ be uniformly distributed over $\mathbb F_p^\times$, and choose $b_i$ by independently rounding $q[t x^i]_p/p$ to one of the two bordering integers, with probabilities preserving the mean. Use least nonnegative representatives inside the brackets. Conditional on $t$, for each fixed word, the difference between the rounded scalar phase and the unrounded phase is represented on the circle by a real mean-zero sum with variance at most $m/(4q^2)$.

Put $a=10\sqrt m/q$ and take the circular arc of radius $a$ around $[tz]_p/p$. Any fixed good word (geometric value $z$) misses this arc with probability at most $1/400$. If a word reads $w\ne z$, let $s$ be the circular distance from $[t(w-z)]_p/p$ to zero. Conditional on $t$ its rounded phase falls in the arc with probability at most $\min(1,(2a/s)^2)$. For $s>2a$ this follows by Chebyshev since the rounding error then has absolute value at least $s/2$. The residue $t(w-z)$ is uniform on the nonzero residues. The conditional bounds therefore average to at most $16a$. Indeed, by monotonicity,
```math
 \frac{2}{p-1}\sum_{j=1}^{(p-1)/2}\min(1,(2ap/j)^2)
   \le \frac{2}{p-1}\int_0^\infty \min(1,(2ap/h)^2)\,dh
   =\frac{8ap}{p-1}\le16a .
```
The arc contains at most $2aq+1$ check values. Bins smaller than the required size together hold at most $(2aq+1)/q$ mass there. The expected good mass outside the arc, plus nine times the expected bad mass inside it, plus this small-bin allowance, is at most
```math
               \rho/400+144a+2a+1/q<\rho .
```
For some realized row and arc the same strict inequality holds. If every sufficiently large bin in the arc had good share less than $9/10$, their good mass would be at most nine times their bad mass. This would account for strictly less than the full good mass $\rho$, a contradiction. This proves (2).

In particular the remaining growth question can be stated as a lower bound on the number of bits in one cyclic check. Does there exist $c>0$ such that $k_p\ge c m$ for all sufficiently large primes? A check involves only the original positions and its modulus is a power of two. The additive uncertainty in (2) is at most $\tfrac12\log_2m+O(1)$.

## The corresponding support question

Write $`g_p=m^{-1}\min_x\ln|\{\sum_{i\in I}x^i:I\subseteq[0,m)\}|`$. Then $E/m\le g_p$. At a mark attaining $\rho$ every dissociated set of sites has size at most $E/\ln2$, since its independent bits alone have no atom larger than $2^{-|J|}$. The shattering bound for the lexicographically first word representing each sum gives
```math
      g_p\le\frac1m\ln\sum_{j=0}^{\lfloor E/\ln2\rfloor}\binom mj.
```
Thus $g_p\longrightarrow0$ exactly when $(-\ln T)/m^3\longrightarrow0$ along any specified sequence of primes. [Proof of the shattering bound on the original sites](which-short-word-slopes-must-occur-on-the-even-positions.md#direct-bounds-for-the-original-positions)

## A constant error on the original short prefix

Set $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. Fix $x$ of order at least $n$. For a fair binary word $I$ on $[0,a)$ let $G(I)=\sum_{i\in I}x^i$ and let $\rho_x$ be its largest atom. Define $k(x)$ as in (2), using these $a$ sites and this mark. A check still takes the form $C(I)=\sum_{i\in I}b_i\bmod 2^k$. Define $k_{\rm pres}(x)$ by also requiring $G(I)=G(J)$ to imply $C(I)=C(J)$ for every pair of words.

There is an absolute $A\ge1$ such that, for every eligible mark at every prime with $a\ge1$,
```math
 \left\lceil\log_2\frac{9}{10\rho_x}\right\rceil
     \ \le\ k(x)\ \le\ k_{\rm pres}(x)
     \ \le\left\lceil\log_2\frac{9A}{\rho_x}\right\rceil .                \tag{3}
```
If all readings are distinct, both minima equal $a$. The lower bound in (3) gives $a$, and the check coefficients $2^i$ distinguish every word. The proof for colliding words constructs a check preserving all the equalities. Its upper and lower bounds differ by an absolute number of bits even when $a$ grows.

### Lifting a word difference

Suppose a nonzero difference polynomial vanishes at $x$. After removing a power of $T$ and changing sign it is a monic ternary polynomial with constant term $\pm1$. Choose a monic irreducible factor $f$ over the integers vanishing at $x\bmod p$. Write $d=\deg f<a$, let $\alpha$ be a root, and write $h=\sum_\sigma\ln^+|\sigma(\alpha)|$. The sum ranges over the $d$ complex embeddings and $\ln^+s=\max(0,\ln s)$. The algebraic integer $\alpha$ is a unit. Jensen's inequality gives $e^h\le\sqrt a$. For any second ternary difference $Q$ of degree less than $a$,
```math
       |\mathop{\mathrm{Res}}(f,Q)|\le a^d e^{(a-1)h}\lt p
```
for every $a\ge2$. Indeed $d\le a-1$ and $(3/2)(a-1)\log_2a<2^a-1<\log_2p$. The first inequality holds at two and three. From three onward the left side grows by at most a factor two at each step, since $a/(a-1)\le3/2$ and $\ln(a+1)/\ln a\le\ln4/\ln3<4/3$. A single bit has no collision. If $Q(x)=0$ modulo $p$, the resultant is divisible by $p$ and must vanish. Conversely $f\mid Q$ implies $Q(x)=0$. Thus reading words at $\alpha$ gives exactly the geometric partition at $x$.

A cyclotomic factor $\Phi_s$ of degree $d$ would imply $`\mathop{\mathrm{ord}}_p(x)\mid s`$. But $s<2^{\varphi(s)+1}\le2^a\le n$. To see the strict inequality, use $s\le2\varphi(s)^2$, by multiplying the prime-power factors in $\varphi(s)^2/s$. For $\varphi(s)\ge5$ its square is strictly smaller than $2^{\varphi(s)}$. The remaining possible totients are $1,2,4$, and equality at $s=8,32$ is excluded by their totients. Consequently $h>0$ and $d\ge2$. [Short-prefix lifting](how-many-root-classes-cover-an-exceptional-subset-sum-fiber.md)

The values $S(I)=\sum_{i\in I}\alpha^i$ lie in the free abelian group $R=\mathbb Z[\alpha]$ with basis $1,\alpha,\ldots,\alpha^{d-1}$. The first $d$ fair bits are uniform modulo $2R$. In particular $\rho_x\le2^{-d}$, so (3) gives the exact integer bound $d\le k(x)$ on every such lift.

### Congruences in the power basis

For a nonzero $v\in R$, write $\nu_2(v)$ for the largest $j$ with $v\in2^j R$. Uniformly over all attained values $z$ of $S$, we claim
```math
 D_z=\sum_{j\ge1}2^{j-1}\Pr(S\ne z,\ S-z\in 2^jR)
       \le A-1,\qquad D_z=O(2^{-d/16})\quad(d\to\infty).              \tag{4}
```
For $j<d/2$ the probability is at most $2^{-d}$ by reduction modulo two. It remains to treat $j\ge d/2$.

Let $u=\sqrt{1-e^{-2h}}$ and $`I_0(h)=u\,\mathrm{arctanh}(u)-h`$. Every single value of a binary prefix of length $b$ at $\alpha$ has probability at most $e^{-b I_0(h)}$. The function $I_0$ is increasing and concave, vanishes at zero, and satisfies $I_0(h)/h\to1$ there. [Binary residue-class estimate and concavity](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Every conjugate of $\alpha$ has modulus at most two by the geometric-series root bound for a monic ternary polynomial. This also holds for the inverse conjugates by reversing the polynomial. Since $\alpha$ is a unit, $2h=\sum_\sigma|\ln|\sigma(\alpha)||\le d\ln2$. Concavity gives
```math
   \frac{d I_0(h)}h\ \ge\ \frac{2I_0(d\ln2/2)}{\ln2}
       \ \ge\ c_0,\qquad c_0=\frac{2I_0(\ln2)}{\ln2}>\frac54 .
```
Indeed the first four terms of the positive series $\sum_{i\ge1}(3/4)^i/(2i(2i-1))=I_0(\ln2)$ exceed $11/25$, and $\ln2<7/10$.

Write $q=2^j$, take $\beta=9/8$ and choose the prefix length
```math
           b=\left\lfloor\min\left(q^{1/12},
                          \frac{9d\ln q}{10h}\right)\right\rfloor .
```
For $j\ge\max(d/2,J_0)$ with $J_0$ sufficiently large and absolute, $b\ge1$ and $b e^{bh/d}\le q^{1/12+9/10}<q$. Any nonzero difference $V$ of two readings of a prefix of length at most $b$ has $|N(V)|\le b^d e^{bh}$. If it belonged to $qR$, its nonzero integer norm would be divisible by $q^d$, which exceeds this bound. For $b>a$ the entire word is covered, so no nonzero difference from the attained value $z$ belongs to $qR$.

Suppose $b\le a$. When $9d\ln q/(10h)$ attains the minimum, the prefix readings embed into $R/qR$ by the norm bound. Conditional on all remaining bits, each coset can contain at most one distinct prefix value. Its mass is at most $e^{-bI_0(h)}\le 2q^{-\beta}$ since $I_0(h)\le\ln2$ and $(9/10)c_0>\beta$.

For the other minimum $b=\lfloor q^{1/12}\rfloor$, suppose first that $d\ge64$. Divide $b$ consecutive powers into $\ell=\lfloor b/d\rfloor$ complete groups of length $d$. Each such group is an integral basis of $R$, since multiplication by $\alpha$ is unimodular. On the dual of $R/qR$ a binary power contributes a factor of absolute value $|\cos(\pi u/q)|$, where $u$ is its pairing with the character. Apply Fourier inversion, discard incomplete-group factors of modulus at most one, and apply Hölder's inequality with exponent $\ell$ to the complete groups. The basis change in each factor permutes the $q^d$ characters, and the sum in that factor then separates by coordinates. This bounds every coset mass by
```math
     \left(\frac1q\sum_{r=0}^{q-1}|\cos(\pi r/q)|^\ell\right)^d
       \le\left(\frac1q+\frac{C}{\sqrt\ell}\right)^d .
```
For the last estimate use monotonicity on each side of the peak and integrate the bound $\cos(\pi t)\le e^{-\pi^2t^2/2}$ on $[0,1/2]$. Here $d\le2j$ and $\ell\ge q^{1/12}/(4d)$ for large $j$. Thus the expression in parentheses is at most $q^{-1/32}$ for all sufficiently large $j$, uniformly in $d\le2j$. Its $d$-th power is at most $q^{-2}$. The same bound applies after conditioning on the remaining bits. For $d<64$ there are only finitely many possible $f$, as their root moduli are bounded by two. Their positive $h$ have a common positive lower bound. For large enough $j$, $9d\ln q/(10h)<q^{1/12}$ throughout this finite set, so the preceding injective-prefix estimate applies. This produces a single absolute $J_0$ in all cases.

Summing gives (4). For $d\ge2J_0$, the low-depth contribution is $O(2^{-d/2})$ and the remaining geometric tail is $O(2^{-(\beta-1)d/2})$. For smaller $d$ the depths below $J_0$ add an absolute constant. All choices of constants are independent of the prefix, the prime, the mark and the chosen attained value.

The same estimates bound the increase of the largest atom on reduction modulo $q=2^j$. If $\rho(qR)$ denotes that reduced peak, then $0\le\rho(qR)-\rho_x\le C q^{-9/8}$ uniformly for $j\ge1$. Take any attained $z$ in a largest reduced fiber and apply the bound for its unequal congruences. For $j<d/2$ use $2^{-d}<q^{-2}$, and the finitely many depths $j<J_0$ are covered by increasing $C$.

### Choosing the check

Choose the images of the $d$ power-basis elements independently and uniformly in $\mathbb Z/q$, $q=2^k$, extending by additivity to $L:R\to\mathbb Z/q$. Set $b_i=L(\alpha^i)$. All genuine geometric equalities survive in this check. For $v\ne0$ the image vanishes with probability $2^{\min(k,\nu_2(v))}/q$, since dividing its coordinates by $2^{\nu_2(v)}$ leaves an odd one. Thus the expected word mass from other attained values that enters the bin of any $z$ is at most
```math
                  \frac{1-\Pr(S=z)+D_z}{q}.                           \tag{5}
```
Choose a peak $z$. For $q\ge9A/\rho_x$ some check has at most $\rho_x/9$ outsider mass in this bin. Its total mass is at least $\rho_x\ge1/q$ and its good share is at least $9/10$. This proves the upper bound. As $d\to\infty$, (4) replaces $9A$ here by $9(1+O(2^{-d/16}))$. Averaging (5) over the value of an independent fair word also bounds the probability, over the check and two words, that different geometric readings get the same check value by $(1+O(2^{-d/16}))/q$ at large degree.

### The remaining finite question

Is $k(x)\ge c a$ for one absolute $c>0$ at every sufficiently large prime and every eligible mark? One obtains the same question using $k_{\rm pres}(x)$. By (3), either assertion is equivalent to a uniform positive lower bound on $-\ln\rho_x/a$. This is also equivalent to the original uniform weighted-mask problem. A positive density of sites on which each residue receives at most one total nonempty weight implies exponentially many sums by adding the weights $2^{-|I|}$. The shattering bound then gives linearly many dissociated sites and an exponentially small peak. Conversely, an exponentially small peak gives exponentially many sums, and shattering again gives a positive density of dissociated sites, which satisfy the weighted cap.

Writing $F_a=(\ln\ln a/\ln a)^3$, the unconditional bound remains
```math
                 k(x)\ge\left(\frac{9}{4\ln2}-o(1)\right)a F_a .
```
At a colliding mark the degree lower bound gives $h\ge(9/4-o(1))F_a$. The prefix estimate gives $-\ln\rho_x\ge a I_0(h)$. When every reading differs, $\rho_x=2^{-a}$. [Degree bound on the log measure](common-roots-of-equal-subset-sums-of-increasing-integers.md#three-subsets-in-a-single-sum-fiber-suffice)

For a small example of (2) at its longer width $m=6$, take $p=7$ and either multiplier of order six. Index its six sites by their actual residues $1,2,3,4,5,6$. The largest binary atom is $10/64$, so (2) requires $k\ge3$. With modulus eight take the check coefficients $(1,2,3,4,6,7)$ in that order. Exactly eight binary words give check value three, and each has geometric sum three modulo seven. This proves $k=3$. The counts follow by expanding $\prod_{i=1}^6(1+X^{b_i}Y^i)$ modulo $X^8-1$ and $Y^7-1$.
