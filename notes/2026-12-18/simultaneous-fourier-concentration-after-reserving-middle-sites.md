# Simultaneous Fourier concentration after reserving middle sites

Use the [prescribed-change experiment](matching-one-prescribed-change-across-two-empty-intervals.md#the-finite-test). Put $m=k^2$, $N=k\lceil\log_2 k\rceil^2$, and take a prime $2^{m-1}<p<2^m$ and a multiplier $x$ of order at least $m$ with all binary sums on $I=[0,k)$ distinct. Let $A,B$ be independent ordinary fair binary readings on the outside blocks $[-k-N,-k)$ and $[2k,2k+N)$, respectively, using the weights $x^i$. For $J\subseteq I$ let $C_J$ be an independent fair binary reading on $J$. Write

~~~math
 \lambda_J=\mathop{\mathrm{law}}(A+C_J,B+C_J),\qquad
 v_i=(x^i,x^i)\in\mathbb F_p^2,\qquad
 F_J(v)=\sum_z\sqrt{\lambda_J(z)\lambda_J(z+v)} .
~~~

Thus $F_\varnothing$ on a diagonal translation is exactly the [product of the two affinities](the-overlap-of-two-translated-binary-count-tables.md#a-scalar-in-one-prime-cycle). For nonempty $J$ the same additional reading enters both tables. Define a probability on frequencies by

~~~math
   \pi_J(\xi)=p^{-2}\left|\sum_z\sqrt{\lambda_J(z)}
                                      e^{2\pi\mathrm i\xi\cdot z/p}\right|^2,
       \qquad
   s_i(\xi)=|\sin(\pi\xi\cdot v_i/p)|.
~~~

Parseval gives $1-F_J(v_i)=2\mathbb E_{\pi_J}s_i^2$. Write $h_j$ for the Shannon entropy in nats of an ordinary fair binary sum on $j$ consecutive powers, and $b=h_N/N$.

**Theorem.** For every positive integer $q$, a single set $J$ with $|J|\le C q b k$ can be chosen such that for **every** $i\in I\setminus J$ and integer $d\ge1$,

~~~math
       \boxed{\displaystyle \mathbb E_{\pi_J}s_i^{2d}
                        \le (C d^3/q)^d.}                            \tag{1}
~~~

Here and below $c,C$ denote absolute positive constants. In particular at each remaining position, for $0\le u\le1$,

~~~math
                 \pi_J(s_i\ge u)\le C\exp(-c(q u^2)^{1/3}).          \tag{2}
~~~

The same $\pi_J$ works for all orders and all remaining positions. There is also a [deterministic bound](#a-deterministic-inequality-at-every-pair-of-frequencies) for the phase at **every** pair of frequencies, robust to omitting individual terms. The estimates are independent of the measure of any algebraic lift.

The bound comes with a structural property. There is a splitting of each outside block and $J$ among $q$ colors with the following properties. Let $\lambda_l$ be the joint table using just color $l$, so the convolution of all $q$ tables is $\lambda_J$. At each remaining $i$, at least $3q/4$ of the tables have total variation distance at most $1/4$ from their translate by $v_i$. Even after removing **any** set of at most $q/4$ colors, (1) and (2) still hold for the convolution of the survivors, with absolute constants. Only the active color tables enter that convolution.

## Consequences for the original finite growth question

Uniform exponential growth means that at every sufficiently large prime $p$ and every multiplier of order at least $\lceil\log_2p\rceil$ there are at least $\exp(c_0\lceil\log_2p\rceil)$ distinct binary sums at that width for some fixed $c_0>0$. If it fails, the [matching reduction](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths) supplies a sequence of tested triples with $b\to0$. Thus for **any** integers $q\to\infty$ with $qb\to0$ we can reserve $o(k)$ positions and get (1) and (2). We give a converse below. This only uses the finite information estimates once the sequence has been selected.

On every prescribed subset $S\subseteq I\setminus J$ with independent fair signs, the same table satisfies

~~~math
       \mathbb E_\epsilon F_J\left(\sum_{i\in S}\epsilon_i v_i\right)
                    \ge 1-C|S|/q.                                   \tag{3}
~~~

Indeed its left side is $\mathbb E_{\pi_J}\prod_{i\in S}(1-2s_i^2)$. Telescope the product, whose factors have modulus at most one, and use (1). For arbitrary deterministic integer coefficients $n_i$ on the remaining sites, the bound becomes $1-C(\sum_i |n_i|)^2/q$ by the triangle inequality for the $L^2$ distance to a translate of $\sqrt{\lambda_J}$. These too hold with any allowed omission of colors. Thus for supports of size $o(q)$ the signed mean affinity tends to one, and for deterministic signings this holds for size $o(\sqrt q)$.

There is also a statement directly about the original tables. For every $v$,

~~~math
              F_J(v)\le
               \sum_{d\in\{-1,0,1\}^J}
                    2^{-|\mathop{\mathrm{supp}}d|}
                         F_\varnothing\left(v+\sum_{i\in J}d_i v_i\right).
                                                                    \tag{4}
~~~

Indeed expand $\lambda_J$ as the equal mixture over reserve words. Bound the square root of the double sum of nonnegative products by the sum of their square roots. Each fixed difference $d$ has $2^{|J|-|\mathop{\mathrm{supp}}d|}$ ordered representations by the two words. In particular when $F_J(v)\ge1/2$ at least one **common** correction on $J$ gives original product affinity at least $2^{-|J|-1}$. If $v$ is a nonempty signed sum on the remaining sites, that corrected displacement is nonzero by middle injectivity.

## Selecting the reserve and the color tables

Color all outside and middle positions independently and uniformly with colors $1,\ldots,q$. For a color $l$ let $A_l,B_l$ be the two outside readings on that color, and $I_l$ its set of middle sites. For a fixed choice of the outside colors put

~~~math
       f_l(U)=\mathsf H(A_l+C_U,B_l+C_U)-\mathsf H(A_l,B_l)
                                      \quad(U\subseteq I).
~~~

For a position $i\notin U$, the increment when it is adjoined is the mutual information about an additional fair bit of weight $v_i$ after observing the sum. It is nonnegative and decreases as $U$ grows, by data processing under independent addition.

We have

~~~math
                        \mathbb E f_l(I_l)\le4kb .                   \tag{5}
~~~

Indeed bound the joint entropy by the sum of the two individual entropies and use independence of $A_l,B_l$. Insert extra sites chosen with probability $1/q$ independently on each intervening gap to increase each individual entropy. Let $a_j$ be the expected entropy on $j$ consecutive sites retained independently with probability $1/q$, with the mask known. Translation is invertible, so the resulting upper bound is $2(a_{N+2k}-a_N)$. The increments of $a_j$ decrease. Each is $1/q$ times the information about a forced first bit in the presence of the other masked bits, and adding a further masked bit decreases this information. Hence $a_{N+2k}-a_N\le 2k a_N/N\le2kb$ by filling in the missing bits. This proves (5).

Run the following procedure independently of the bit values, using the color assignments. Start with $J_l=\varnothing$ for every $l$ and visit all middle sites in increasing order. At site $i$, mark the pair $(i,l)$ if the increment of $f_l$ at $i$ with its **current** $J_l$ exceeds $\gamma=1/32$. For each marked pair, add $i$ to $J_l$ if it has color $l$. The marks are decided before inspecting the color at $i$. Let $M$ be the total number of marks and $R$ the number of additions. Then

~~~math
         \mathbb E M=q\mathbb E R,\qquad
         \gamma R\le\sum_l f_l(I_l),\qquad
         \mathbb E R\le 4qkb/\gamma .
~~~

Include in $J$ both the added sites and every site with more than $q/4$ marks, keeping its original color. Its size is at most $R+4M/q$, of expectation at most $20qkb/\gamma$. Fix a coloring attaining this bound. At every site outside $J$, at least $3q/4$ colors had increment at most $\gamma$ at the time of the visit. This remains true for their final subsets $J\cap I_l$ by the decrease of the increments.

The information for a fair bit distinguishing a law $\lambda$ and its translate is the mean of the two relative entropies to their midpoint. Pinsker's inequality bounds it below by half the squared total variation distance between the two laws. Thus each of the stated colors has distance at most $\sqrt{2\gamma}=1/4$. This proves the structural property.

## A deterministic inequality at every pair of frequencies

There is a consequence with no exceptional frequencies. Put $s(t)=|\sin(\pi t/p)|$ on the prime cycle. For the same $J$ and every $\xi,\eta\in\mathbb F_p$ put

~~~math
     E(\xi,\eta)=
       \sum_{j\in[-k-N,-k)}s(\xi x^j)^2
       +\sum_{j\in[2k,2k+N)}s(\eta x^j)^2
       +\sum_{j\in J}s((\xi+\eta)x^j)^2 .
~~~

Even after deleting **any** $\lfloor q/4\rfloor$ individual summands from this expression, the remaining sum $E'$ satisfies

~~~math
           q\max_{i\in I\setminus J}s((\xi+\eta)x^i)^2
                                        \le 5 E'(\xi,\eta).          \tag{6a}
~~~

The maximum over the empty set is zero. The pair of frequencies and the omitted summands can all depend on the target $i$. The [row test with two recurrences](a-square-root-erasure-bound-for-matching-three-binary-readings.md) uses the same addition of phases in the middle. Here only the reserve contributes middle terms to the right side.

Indeed write $\chi(z)=e^{2\pi\mathrm i(\xi,\eta)\cdot z/p}$. On a good color $l$, if $Z$ has its joint law, set $a=\mathbb E\chi(Z)$. The laws of $Z$ and $Z+v_i$ have a common submeasure of mass at least $3/4$. Integrate
$|a-\chi(v_i)a|^2\le2|a-\chi(z)|^2+2|\chi(z)-\chi(v_i)a|^2$
over that submeasure. Each squared error integrates to at most $1-|a|^2$ by using the corresponding full measure. Thus
$3|a|^2 s((\xi+\eta)x^i)^2\le4(1-|a|^2)$.
Also $1-|a|^2$ is bounded by the part of $E$ in color $l$, by multiplying the squared binary characteristic functions. If $t=s((\xi+\eta)x^i)^2$, this gives a lower bound $3t/(4+3t)\ge 3t/7$ for each good color. Use $3q/4-\lfloor q/4\rfloor\ge q/2$ surviving good colors. This gives $q t\le(14/3) E'$.

In particular, to prove uniform exponential growth it suffices to exhibit fixed $q$ and $\rho>0$ such that at every sufficiently large test and every $|J|\le\rho k$, there is a pair of frequencies violating (6a) after the permitted deletions. Indeed any sequence with $b\to0$ would eventually have a smaller reserve satisfying (6a).

## Fair bits in a prescribed direction

Fix one remaining $i$, put $v=v_i$, and keep any allowed collection of surviving colors. At least $q/2$ colors are good for this $i$. As in the [one-direction extraction](the-cost-of-unbalanced-first-and-last-bit-tables.md#a-subgaussian-bound-for-the-first-sign), on a good color put $\tau(z)=\min(\lambda_l(z),\lambda_l(z+v))$. Then

~~~math
      \sum_z\tau(z)\ge3/4,\qquad
          (\tau(z)+\tau(z-v))/2\le\lambda_l(z).
~~~

So with probability at least $3/4$ a sample of this color is generated by adding a fresh fair bit times $v$ to a residual variable. Use the submeasure on the left with that probability, normalizing $\tau$ for the residual, and use the nonnegative difference measure otherwise. Make the choices independently across colors.

Let $L=\lfloor q/8\rfloor$. The probability of fewer than $L$ successes is at most $e^{-cq}$ by the bounded differences inequality on the independent choices. On the complementary event keep the first $L$ extracted bits and put everything else into a residual independent of them. Thus the law $\lambda$ of the surviving sum has a decomposition

~~~math
  \lambda=(1-\eta)\lambda_*+\eta\lambda',\qquad
  \eta\le e^{-cq},\qquad
  \lambda_*=\mathop{\mathrm{law}}\left(Z+\sum_{j=1}^{L}B_j v\right) .  \tag{6}
~~~

The $B_j$ are independent fair bits independent of $Z$. This decomposition is allowed to depend on $i$. The underlying law $\lambda$ is common to all remaining sites.

## A Fourier estimate for the square root of a binomial convolution

For $L\ge1$ and any law $`\lambda_*`$ in (6), let $T_v$ translate functions by $T_v f(z)=f(z-v)$. We prove for all integers $d\ge1$ that

~~~math
            \left\|\left(\frac{I-T_v}{2}\right)^d
                         \sqrt{\lambda_*}\right\|_2^2
                   \le (C d^3/L)^d,                                \tag{7}
~~~

where the norm is for counting measure. This estimate applies on any finite abelian group and is uniform in the residual distribution, even if the binomial translates wrap around.

Take $d$ additional fair bits in direction $v$, independent of the others, and set $n=L+d$. Denote the sum of $Z$ and all $n$ terms by $Y$, of law $\bar\lambda$. Write $\epsilon_j=1-2B_j$. Given $Y=y$, let $R_y$ be the density of the last $d$ signs against the uniform sign cube. At a vector $\sigma$ of signs with $a(\sigma)$ negative entries this is

~~~math
                   R_y(\sigma)=
                   \frac{\lambda_*(y-a(\sigma)v)}{\bar\lambda(y)}.
~~~

Use only $y$ of positive probability. At omitted points every translated value in the numerator is zero. With $\chi_S(\sigma)=\prod_{j\in S}\sigma_j$ on the $d$-cube, the left hand side of (7) is exactly

~~~math
        \mathbb E_Y\left|
            \mathbb E_\sigma \chi_{[d]}(\sigma)\sqrt{R_Y(\sigma)}
                       \right|^2 ,                                  \tag{8}
~~~

where $\sigma$ is uniform on the cube and $`[d]=\{1,\ldots,d\}`$. This follows by expanding the signed binomial difference at each $y$.

By exchangeability of all $n$ signs given $Y$, the coefficient of $R_Y$ at any $\chi_S$ with $|S|=l$ equals $M_l(Y)$, the conditional expectation given $Y$ of

~~~math
                   U_l=\binom nl^{-1}
                          \sum_{|E|=l}\prod_{j\in E}\epsilon_j .
~~~

For any integer $a\ge1$,

~~~math
                  \mathbb E |M_l(Y)|^{2a}
                         \le (2al/n)^{al}.                          \tag{9}
~~~

Indeed by conditional Jensen it suffices to bound the moment of $U_l$. Choose a random permutation of the $n$ indices and form $l$ disjoint groups of size $s=\lfloor n/l\rfloor$. The product of the group averages of signs, averaged over the permutation, is $U_l$ because picking one index per group gives a uniform $l$-subset. By Jensen and independence the desired bound follows from the $2a$ moment of a fair-sign average. More explicitly this moment is at most $(2a-1)!!/s^a\le (a/s)^a$ by pairing equal indices in a nonzero term and using the arithmetic mean of the first $a$ odd numbers. Since $s\ge n/(2l)$ this proves (9).

Set $W=\max_{1\le l\le d}|M_l(Y)|^{1/l}$. For $l\le d$ use (9) at $a=\lceil d/l\rceil$ and monotonicity of probability norms to obtain

~~~math
                    \mathbb E W^{2d}\le d(4d/n)^d.                   \tag{10}
~~~

At a fixed $Y$ we claim that the absolute inner average in (8) is at most $(C d W)^d$. The case $W=0$ is immediate. When $4dW\ge1/2$ use the trivial bound one by Cauchy–Schwarz, increasing $C$ to eight. Otherwise insert a complex variable $z$ into the Walsh expansion,

~~~math
         R(z,\sigma)=1+\sum_{l=1}^d z^l M_l(Y)
                                          \sum_{|S|=l}\chi_S(\sigma).
~~~

On $|z|\le 1/(4dW)$ we have $|R(z,\sigma)-1|\le e^{1/4}-1<1/2$. The analytic square root taking value one at zero therefore has modulus at most two and at $z=1$ gives the desired square root. The analytic function $\mathbb E_\sigma\chi_{[d]}(\sigma)\sqrt{R(z,\sigma)}$ vanishes to order at least $d$ at zero, since a term in a coefficient of degree $j$ is a product of characters whose sets have total size $j$. For $j<d$ its average against the full character vanishes. Applying the maximum principle after division by $z^d$ bounds its value at one by $2(4dW)^d$. This proves the claim, and (10) in (8) gives (7).

The difference operator $(I-T_v)/2$ is a contraction. Also $`\|\sqrt\lambda-\sqrt{\lambda_*}\|_2^2\le \|\lambda-\lambda_*\|_1\le2\eta`$ by (6). Thus replacing $`\lambda_*`$ in (7) by $\lambda$ costs at most a factor two and an additive $4e^{-cq}$. For $q\ge16$ we have $L\ge q/16$ and $e^{-cq}\le d!/(cq)^d$. For smaller $q$ use the trivial bound one. Applying Parseval to the difference proves (1), including after any allowed omission of colors. Markov at $d$ a sufficiently small constant times $(q u^2)^{1/3}$ rounded down gives (2), using the trivial probability bound when this rounds to zero.

## A converse and a finite test

For a tested pair consider

~~~math
        B_{k,p,x}=\min_{J\subseteq I}
             \left(\frac{|J|}{k}+\max_{i\in I\setminus J}
                           \mathbb E_{\pi_J}s_i^2\right),
~~~

with the empty maximum taken as zero. Then

~~~math
           c\,\frac{h_{N+2k}-h_{N+k}}{k}
                        \le B_{k,p,x}\le C\sqrt b .                  \tag{11}
~~~

For the upper bound use (1) with $q=\lceil b^{-1/2}\rceil$. For the lower bound the entropy gain in the joint outside observation from adding the full middle word is at least $h_{N+2k}-h_{N+k}$. Indeed keep only the right reading and give it independent noise on the intervening gap, which can only decrease its information about the middle word. Add the sites of $J$ first, at cost at most $|J|\ln2$. For the other sites the gain is at most that of adding each bit separately to $\lambda_J$, by the same decrease of increments used in (5). The gain for a bit at $i$ is at most $C(1-F_J(v_i))$. To check this, let $m$ be the midpoint of the two conditional laws and $z$ their difference divided by their sum at a given point. The information is bounded above by $\mathbb E_m z^2$ using $\ln t\le t-1$, and $1-F_J(v_i)=\mathbb E_m(1-\sqrt{1-z^2})\ge\mathbb E_m z^2/2$. This proves (11).

Under uniform exponential growth the left side of (11) stays bounded below by a positive constant by the [longer width entropy comparison](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths). Under failure we obtained a sequence with the right side tending to zero. Thus proving a fixed positive lower bound for $B_{k,p,x}$ would suffice, even considering only those small reserves that give the concentration in **all** orders in (1) and survive the color omissions. The existence of an obstruction to these simultaneous estimates at every eligible triple is open. The reserve is essential to the argument here. It gives no unconditional exponential upper bound on the original unmodified two-table affinity.
