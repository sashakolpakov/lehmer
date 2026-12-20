# Choosing one of two neighbours at almost every position of a spaced sample

A parity bit lets the minimum spacing approach the full average gap on all but an arbitrarily small fraction of the positions in a balanced equal-sum identity. There are exponentially many different supports even after fixing the exceptional terms. The method keeps two nearby candidates at each sampled position.

## A test using pairs of powers

Take $n=\lceil\log_2 p\rceil$ at an odd prime and $x$ of order at least $n$. Let $b$ be the least integer for which the first $n$ powers have at most $2^b$ distinct ordinary binary sums. Set

~~~math
      k=b,\qquad h=\lfloor (1-\delta)(n-1)/k\rfloor,\qquad
      0<\delta<1.
~~~

Sample a uniform $k$-set $K$ of positions in $[0,n-1)$ with all gaps greater than $h$, on a line or including the wraparound gap on the cycle of $n-1$ positions. At each $i\in K$ offer the pair $i,i+1$. In the sparse range $k/n\to0$ these pairs are disjoint.

**Theorem.** Under failure of uniform exponential growth, on the [long prime reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) with $k\to\infty$ and $k/n\to0$, the following holds for every fixed $\delta,\epsilon\in(0,1)$ with probability at least $1-e^{-c k}$ for some $c>0$.

* One can fix at most $\epsilon k$ exceptional pairs, prescribing both signed digits from $`\{-1,0,1\}`$ on each of them.
* On all remaining pairs choose exactly one of $i,i+1$. At least $2^{(1-\epsilon)k}$ different choices of those positions admit signs $\pm1$ completing the prescribed digits to a word $u$ with

~~~math
                   \sum_j u_j x^j=0,\qquad \sum_j u_j=0.
~~~

Every chosen ordinary position is at distance at least $h$ from every other occupied position. Only the fixed exceptional pairs can contain a short gap. Equivalently, after the exceptional terms are removed all these choices admit the same target sum and sign imbalance. We do not obtain a zero target after removal.

For a real expanding root $e^H$ at a Salem lift we have $nH/k\to\ln2$, so the minimum ratio between consecutive ordinary terms can be taken arbitrarily close to two from below. With a ratio at least two throughout, the largest magnitude strictly exceeds the sum of all smaller ones by the finite geometric series. The exceptional terms and the side from which we approach two both matter.

## An entropy bound for a uniform family of positions

Use the setup of the [spaced sample estimate](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#the-two-generating-functions). At a nontorsion unit $\beta$ of degree $d$ assume

~~~math
        H=\ln M(\beta)\to0,\qquad M=nH,\qquad
        d\ln(6n)=o(M),\qquad M/k\to\ln2 .
~~~

The prime reductions preserve all binary equalities. We work at the unit throughout. Write $N=n-1$ and $L_j$ for the number of allowed $j$-sets of centres in $[0,N)$. Replacing $n$ by $N$ in the spacing and probe bounds changes $nH$ by $o(k)$.

We record the argument for word entropies used twice below. Let the ordered centres be uniform on all orderings of sets in a family of relative size $e^{-o(k)}$. The letters consist of the centres and symbols from a fixed finite alphabet, with a uniform ordering independent of the symbols given the labelled set. We allow projections of the symbols, keeping the centres unchanged. The position word $\mathcal I$ alone has entropy

~~~math
              \mathsf H(\mathcal I)=\ln(k!L_k)-o(k)=k\ln N-O(k).
~~~

Use a short prefix $P$ of full letters, a short block and a suffix of length $j$, with $(k-j)/k$ arbitrarily small. If a projected word has total value zero then, given $P$, its block sum is determined by the block and also by the suffix. Its conditional entropy is thus a lower bound on their conditional mutual information.

In our applications a specified class of marked letters at centre $i$ has values

~~~math
                   c\,\beta^i v
~~~

where $c\ne0$ is common to the class and $v$ is from a fixed finite set of integer vectors. Mark full letters having probability at least $\alpha/N$ at the next slot given $P$. For any such class, let $d_c(i)$ be the rank of its marked vectors at $i$. The [block estimate (7)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#tilting-and-the-block) gives the mutual information lower bound

~~~math
                   H\,\mathbb E\sum_i d_c(i)-\xi k .                 \tag{1}
~~~

Indeed the full entropy deficit is $O(k)$, the full letters are exchangeable and the block sum has conditional entropy $O(k)$ by the common information bound. In [comparing independent probes](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available), retain only probes at the selected marked letters, keeping the full block as the reference law. The [independent rank estimate](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) is unchanged by a common nonzero factor on all these probes because multiplication by it is injective. We use only finitely many classes and projections, choosing the block parameters to work for all at once as in the block estimate. In particular we may **average** two bounds (1) for the same information. We do not add the two ranks without dividing by two.

Here is a convenient form of the suffix estimate. For any functions $|f_i(P)|\le C$,

~~~math
        \mathbb E\sum_{l\ {\rm in\ suffix}} f_{I_l}(P)
                 \le \frac{k}{N}\mathbb E\sum_i f_i(P)+\xi k,       \tag{2}
~~~

where $I_l$ is the centre in slot $l$. As in the [active position argument](shannon-entropy-in-the-comparison-of-opposite-binary-words.md#averaging-the-number-of-active-positions), the suffix position entropy given $P$ is between $\ln(j!L_j)-O_\delta(k-j+1)-o(k)$ and $\ln(j!L_j)$. Indeed the earlier positions and prefix symbols cost at most $(k-j)(\ln N+O(1))$ and the spacing counts have $\ln(k!L_k)=\ln(j!L_j)+(k-j)\ln N+O_\delta(k-j+1)$. Use the [weighted count (4)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions) conditional on the prefix, with weight $\theta f_i$. After division by $\theta$ the error is at most

~~~math
         O_{\delta,C}\big(\theta k+(k-j+1+\ln k)/\theta\big)+o(k)/\theta .
~~~

Choose $\theta$ small, then the prefix and block short enough, for (2). We use (1) and (2) with arbitrarily small fixed errors on further subsequences of any subsequence. Take the marking threshold small before fixing the block parameters. For each projected entropy we may charge the prefix in full, the projected block and suffix separately given the prefix, and subtract (1). Apart from the suffix symbols and this subtraction, the cost is at most $\ln(k!L_k)+O_\delta(k-j+1)$.

## The entropy given the parities

On the $2k$ offered bits let $f$ read the sum of the powers selected by the bits together with the number selected. Its image size $S$ satisfies $\ln S\le M+o(k)$ by the embedding bound. In each pair draw a fair parity $X_i$ and a fair bit $B_i$, independently, giving the bits

~~~math
                  (B_i, B_i\mathbin{\oplus}X_i).
~~~

For fixed $K$ let $L(K)$ be the entropy of the reading given the parity word. We claim that for every fixed $\eta>0$,

~~~math
                 \Pr\{L(K)< k\ln2-\eta k\}\le e^{-c_\eta k}.        \tag{3}
~~~

Otherwise there is a subsequence with an exceptional family of relative size $e^{-o(k)}$. Sample uniformly there and let $\overline L$ be the mean of $L(K)$. Given $K,X$, draw the actual reading and then draw two conditionally independent versions $B,C$ of the bits with this reading. The entropy of the ordered word of centres with symbols $(X_i,B_i,C_i)$ is

~~~math
                  \ln(k!L_k)+3k\ln2-\overline L-o(k).
~~~

The total of the values $(B_i-C_i)(1+(-1)^{X_i}\beta)\beta^i$ is zero. For $e=0,1$ call a site active in class $e$ if a marked letter there has $X_i=e$ and $B_i\ne C_i$. Write $d_e(i)$ for this indicator and put $u=(2N)^{-1}\mathbb E\sum_{i,e}d_e(i)$. Since $1\pm\beta\ne0$, averaging (1) over the two classes charges $uNH-\xi k$.

The parity and $B$ bits cost at most $2j\ln2$ on the suffix. In an inactive class at its site the $C$ bit equals the $B$ bit except on unmarked letters, with probability at most $8\alpha$ per slot given $P$. The error flags and their bits cost $O(k\alpha\ln(1/\alpha))$. The remaining $C$ bits cost at most $\ln2$ per active slot.

To count these slots, the parity word is independent and fair given $\mathcal I$. Therefore, as in the [prefix divergence bound (7)](shannon-entropy-in-the-comparison-of-opposite-binary-words.md#why-bias-survives-the-prefix),

~~~math
    \sum_{l\ {\rm in\ suffix}}\mathbb E
       D\big(\mathcal L(X_{I_l}\mid P,I_l)\Vert\mathop{\mathrm{Bern}}(1/2)\big)
                          \le 3(k-j)\ln2 .
~~~

This follows by independence given the entire position word, the prefix symbol entropy bound and convexity on dropping the extra positions. By Pinsker and Cauchy–Schwarz the expected number of active slots differs from the expected sum of $(d_0(I_l)+d_1(I_l))/2$ by $O(\sqrt{k(k-j)})$. Apply (2) to bound it by $uk$ plus arbitrarily small errors on scale $k$. The entropy upper bound is thus

~~~math
             \ln(k!L_k)+2k\ln2+u(k\ln2-NH)+\text{error}.
~~~

The term with $u$ is $o(k)$ and the remaining error divided by $k$ can be made arbitrarily small. This contradicts the assumed upper bound on $\overline L$ and proves (3).

## Opposite parities give many signed words

Couple two fair parity words with independent coordinate pairs of correlation $-w$ in sign notation, $0<w<1$. Conditional on both parity words draw the remaining bits independently on the two sides. Let $A$ be the probability that the readings agree at fixed $K$. By the [entropy comparison (3)](shannon-entropy-in-the-comparison-of-opposite-binary-words.md#a-finite-entropy-inequality-for-negative-correlation),

~~~math
                \ln A\ge-\ln S-\frac{2w}{1-w}(\ln S-L(K)).           \tag{4}
~~~

Here the function of parity is randomized. Indeed take $g_y(X)$ to be the conditional probability of reading $y$ given parity $X$ in that proof. Conditional independence on the two sides gives $A$ by summing the two-function averages for $g_y$, and the sum of the relative entropies with weights $\mathbb E g_y$ is the mutual information of the parity and reading. This proves (4) with the same argument, allowing zeros of $g_y$ by restriction to its support in Jensen's inequality.

Write $a=(1-w)/2$. With probability $1-a$ the parities differ. Then the difference of the two binary words on that pair is one of

~~~math
                     (1,0),\ (-1,0),\ (0,1),\ (0,-1)
~~~

with equal probabilities. Call these the ordinary symbols. On equal parities the difference is zero or has two nonzero entries. Call these exceptional. The symbols are independent across pairs.

For any fixed $\gamma,\nu>0$ choose $a>0$ so small that the probability of more than $\gamma k$ exceptions is at most $e^{-2k}$, by the binomial tail bound. With this $w$ fixed take $\eta$ sufficiently small in (3). By (4) the probability of equal readings is at least $\exp(-k\ln2-\nu k/3)$ except on a family of exponentially small probability, for large inputs. We can assume $\nu<1$. Every word with at most $\gamma k$ exceptions has probability at most $4^{-(1-\gamma)k}$. Thus, taking $\gamma$ small enough in terms of $\nu$, there are at least

~~~math
                               \exp(k\ln2-\nu k)                    \tag{5}
~~~

different signed words with both sums zero and at most $\gamma k$ exceptions, outside an exponentially small event. The parameters $\nu$ and then $\gamma$ may be taken arbitrarily small.

## Removing the multiplicity of signs

A record retains the full signed exceptional symbols and the choice of occupied position on each ordinary pair. We show that for each fixed $\lambda>0$ the number of records in (5) is at least $\exp(k\ln2-\lambda k)$, except on an exponentially small event, when $\nu,\gamma$ are sufficiently small.

Otherwise take a family of relative size $e^{-o(k)}$ where (5) holds and the record count is too small. For each $K$ there, choose a uniform successful signed word among all those with at most $\gamma k$ exceptions. Given the record, choose another independently with the same conditional law. Order the centres uniformly. Let $W_1$ include the first word with the centres, and $W_2$ both. By (5) and the entropy bound on the record,

~~~math
 \begin{aligned}
        \mathsf H(W_1)&\ge\ln(k!L_k)+k\ln2-\nu k-o(k),
          \\ \mathsf H(W_2)-\mathsf H(W_1)&\ge(\lambda-\nu)k .
 \end{aligned}                                                       \tag{6}
~~~

Use a prefix of the full word $W_2$ and bound $(1-t)\mathsf H(W_1)+t\mathsf H(W_2)$ for small fixed $0<t<1$. In each projection the sum of the signed powers is zero. At centre $i$, for each ordinary offset $e=0,1$ consider the marked full letters using $i+e$. In projection one let $d_1(i,e)$ be the indicator that such a letter exists. In projection two let $d_2(i,e)$ be the rank of the marked pairs of signs at this offset. Set

~~~math
       A_i=\sum_e d_1(i,e),\qquad
       B_i=\sum_e\big(d_2(i,e)-d_1(i,e)\big),
            \qquad 0\le B_i\le A_i\le2 .
~~~

The two classes use factors $1,\beta$ respectively in (1). Averaging over them for each projection charges at least

~~~math
                   \frac H2\mathbb E\sum_i(A_i+tB_i)-\xi k .         \tag{7}
~~~

On the suffix, flag the exceptional symbols and the unmarked letters. Their expected count is at most $(\gamma+C\alpha)k$ by the definition of the family and exchangeability given the prefix, with $C$ the alphabet size. Their flags and symbols cost $O(k(\gamma+C\alpha)\ln(1/(\gamma+C\alpha)))$ for small parameters.

For the remaining symbols at centre $i$, the offset is common to the two projections. The first sign costs at most $\ln2$. The second is determined by the first at rank one and costs at most $\ln2$ at rank two. Thus, including the entropy of the offset, the weighted symbol entropy at this centre is bounded above by

~~~math
   \ln\big(2(A_i+(2^t-1)B_i)\big)
       \le f_i:=2\ln2-\frac{2-A_i}{2}+\frac{2^t-1}{2} B_i
                       \qquad(A_i>0).
~~~

This uses the entropy bound against weights $1$ and $2^t$ on the available offsets and $\ln x\le x-1$. The upper bound $f_i$ is nonnegative even at $A_i=0$, when no remaining symbol can occur. We may consequently sum it over all suffix slots by conditional subadditivity given the positions and flags.

Apply (2) to these $f_i$ and subtract (7). The resulting contribution per slot is at most the maximum over $0\le B\le A\le2$ of

~~~math
 \begin{aligned}
      2\ln2-\frac{2-A}{2}+\frac{2^t-1}{2}B-\frac{\ln2}{2}(A+tB)
           &=\ln2-\frac{1-\ln2}{2}(2-A)+\frac{2^t-1-t\ln2}{2} B
            \\ &\le\ln2+O(t^2),
 \end{aligned}
~~~

up to arbitrarily small errors since $NH/k\to\ln2$. The weighted entropy is therefore at most $\ln(k!L_k)+k\ln2+O(t^2 k)$ plus the errors just described. This contradicts (6) by taking $t$ sufficiently small in terms of $\lambda$, then $\nu,\gamma$ small enough and finally the block and flag errors small.

There are at most $\sum_{l\le\gamma k}\binom kl 5^l$ choices of exceptional locations and symbols, whose log divided by $k$ tends to zero as $\gamma\downarrow0$ in the large-size limit. Take $\lambda<\epsilon\ln2/2$, then $\gamma<\epsilon$ sufficiently small and fix one such choice by pigeonholing. This proves the theorem.

## Changing only a few positions of the original sample

One can dispense with the pairs in the sampling rule. Use the same $k=b$ as above. Take $V$ uniform among the $k$-sets in $[0,n)$ with gaps greater than $g=\lfloor(1-\delta)n/k\rfloor$, on the line or circle. For every fixed $\epsilon,\delta\in(0,1)$ on the same long reductions, except with probability $e^{-\Omega_{\epsilon,\delta}(k)}$, there is a balanced signed return of the following form.

* At all but $\epsilon k$ sites of $V$ retain exactly that site with sign $+1$ or $-1$.
* At each remaining site $v$ one may use arbitrary digits in $`\{-1,0,1\}`$ on $v$ and one of its two immediate neighbours in $[0,n)$, leaving all other positions outside $V$ unused.

In particular the support of a balanced return has symmetric difference at most $2\epsilon k$ with $V$. The allowed correction sites are local.

First take the pair experiment with gap parameter $h=g-2$. The proof works without change since $hk/N\le1-\delta$ eventually, or one may use $\delta/2$ in all spacing estimates. For a typical $K$, fix the exceptional pairs and their signed symbols given by the theorem with tolerance $\lambda>0$ small. Assign arbitrary fixed offset bits on those pairs and extend each successful choice to an offset word of length $k$. This gives a family $\mathcal F$ of at least $2^{(1-\lambda)k}$ offset words. For a uniform independent offset word $U$ let $D$ be its Hamming distance to $\mathcal F$. Changing one bit changes $D$ by at most one. Hence

~~~math
       \Pr(D-\mathbb E D\ge t),\ \Pr(D-\mathbb E D\le-t)
                                  \le e^{-2t^2/k}\qquad(t\ge0).
~~~

Indeed the martingale of conditional expectations on exposing the bits has increments conditionally of the form $\pm a$ with $a\le1/2$ in absolute value, so its exponential moment at $s$ is at most $\exp(ks^2/8)$ by $\cosh u\le e^{u^2/2}$. Since $\Pr(D=0)\ge 2^{-\lambda k}$ the lower tail gives $\mathbb E D\le k\sqrt{\lambda\ln2/2}$. Choose $\lambda<\epsilon/2$ with this last bound below $\epsilon k/4$. The upper tail now gives $D\le\epsilon k/2$ except with exponentially small probability. Thus at most $\epsilon k$ pairs need any change to the representative $i+U_i$, including the original exceptional pairs.

Finally start from $V$ instead. For each $v\in V$ choose an independent fair offset bit $U_v$, forcing it to zero at $v=0$ and to one at $v=n-1$ if these occur. Use the centres $v-U_v$ with the same bits attached. This map on sets with bits is injective, all centres are in $[0,N)$, and their gaps exceed $g-2$ even on shrinking the circle by one position. The mass of each image is at most $4e^{o(k)}$ times its mass in the uniform pair experiment with independent fair offsets. Indeed the forced bits cost a factor at most four. The log ratio of allowed set counts on changing $(n,g)$ to $(n-1,g-2)$ is $O_\delta(1+k^2/n)=o(k)$ by the [line and circle formulas](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions). This follows by changing the top argument of the binomial by $O(k)$ when it is at least a fixed multiple of $n$. The exponential probability bound therefore transfers to $V$. This proves the assertion.

A uniform positive probability of needing a positive fraction of changes for these samples would suffice for uniform exponential growth. The argument here does not force such a loss.
