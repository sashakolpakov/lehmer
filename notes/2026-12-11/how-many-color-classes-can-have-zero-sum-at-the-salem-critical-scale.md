# Many distinct color readings and a heavy balanced zero fiber at the same power list

Let $\beta=e^H$ be a real Salem number below two, and let $n=\lfloor\log_2p\rfloor$ at a prime admitting a root $y$ of its minimal polynomial. A fixed signed word on $m$ sites assigns each occupied site a weight $+y^i$ or $-y^i$. A coloring assigns each occupied site one of $b\ge2$ labels. Its reading is the vector of the $b$ sums in the prime group. When $b\mid m$, call a coloring balanced if each label occurs $m/b$ times.

Suppose a family of Salem numbers has $H\to0$. At each source fix $b=b(H)$ and let width tend to infinity first. Write $T=bH$ and $D=\ln(1/H)$. In the critical range $T/D\to c\in(0,\infty)$, there are signed words on $m\ge(1-O(H)-o_{n\to\infty}(1))n$ sites, with $b\mid m$, for which both of the following hold.

* The logarithm of the number of distinct **balanced** readings, divided by $m$, is $(\min(c,1)+o(1))D$ in the successive limits.
* Among the uniform balanced colorings of those same sites, the probability of the **zero vector** is at least $\exp[-m(\ln T+O(1)+o_{n\to\infty}(1))]$. In particular the logarithmic cost per site is at most $\ln D+O_c(1)$.

Every class in this second assertion can be required to contain a proper nonempty zero subsum. Requiring equal class sizes and measuring the support of the entire colored reading therefore allow a large zero fiber. The short-factor criterion for Lehmer requires its parts to be primitive. [Single-word criterion](https://github.com/1337isnot1337/solved-conjectures/pull/1332)

## A code using permutations of consecutive positions

The support lower bound works for **any** signed word on any ordered mask with reading at a number of modulus $e^H>1$. Use decreasing exponents, so that magnitudes decrease by at least a factor $a=e^{-H}$ at each occupied step. Split the occupied list into consecutive blocks of $b$ positions. Give the same consecutive band of positions in every block a permanent palette of $l$ colors, with different bands using disjoint palettes and the band sizes summing to $b$. Within a band place a permutation of its colors. Each color occurs once per complete block, ensuring exact balance when $b\mid m$.

If the two positions of a color in the first block where two codewords differ have band-offset difference at least $d_l$, the difference between the corresponding signed weights is at least $H d_l$ times the magnitude at the later position. This follows from $e^v-1\ge v$ and the reverse triangle inequality, independently of the signs. All future occurrences of this color in the two words together have magnitude at most that same magnitude times $2a^{b-l}/(1-a^b)$. Indeed the earliest possible occurrence in the next band for that color is at least $b-l+1$ occupied steps beyond the latest possible occurrence in this band, and the earliest positions of successive bands are $b$ occupied steps apart. Omitting exponent sites only increases these gaps. Thus it suffices to take

```math
            d_l=1+\left\lfloor
               \frac{2\exp(Hl-T)}{H(1-e^{-T})}\right\rfloor .
```

In the maximum coordinate distance on the list of positions of the colors, a ball of radius $d_l-1$ about a permutation has at most $(2d_l-1)^l$ permutations. Greedy deletion gives at least $l!/(2d_l-1)^l$ permutations with pairwise distance at least $d_l$. Use such a code independently in every band and every block. At the first different block some color certifies that the readings differ by the preceding estimate.

For $1\ll T\le2D$, split $b$ as evenly as possible into $\lceil T\rceil$ bands. Then $l\asymp 1/H$, $Hl=O(1)$, and $\ln d_l\le(D-T)_++O(1)$. Using $l!\ge(l/e)^l$ gives a log support per occupied site of at least $\min(T,D)-O(1)$ on complete blocks. For $T\ge2D$, use two nearly equal bands. The formula gives $d_l=O(1)$ and a lower rate of $\ln b-O(1)$. Thus for every $T\to\infty$ the lower rate is at least $(1-o(1))\min(T,\ln b)$. In the intermediate range $D<T\le2D$, use $\ln b=D+O(\ln D)$ for this relative bound.

At a fixed Salem source, the log rate for $m=n$ is at most $\min(\ln b,(b-1)H)+o_{n\to\infty}(1)$. Each coordinate takes at most $e^{nH+O_\beta(\ln n)}$ values by the conjugate box count, and the total of the coordinates is prescribed. For a nearly full mask the second upper bound per occupied site is multiplied by $n/m$. All statements transfer to the indicated prime roots at sufficiently large widths. A nonzero native signed difference has norm at most $n^{[\mathbb Q(\beta):\mathbb Q]}e^{(n-1)H}<p$, including differences within a color. [Conjugate box, prime transfer and upper bounds on individual coloring probabilities](counting-colorings-of-one-signed-power-word-at-a-prescribed-target.md)

## Constructing a heavy zero reading

This finite construction works for any abelian list of length $N$ with $K$ ordinary subset sums. Put $L=\ln K$, $h=L/N$ and assume $L\ge1$, $h$ sufficiently small and $bh\ge1$. There is one signed return on $m_0\ge N-O(L)$ sites for which independent uniform $b$-coloring gives

```math
                     \Pr(X=0)\ge \exp[-m_0(\ln(bh)+C)]                \tag{1}
```

with an absolute $C$. Start on the entire list. If the remaining mask has $v\ge 2L/\gamma$ sites, take $s=\lfloor\gamma v/L\rfloor$ with a sufficiently small absolute $\gamma>0$. Independently draw two fair binary tapes on these sites and assign a common independent uniform $s$-color to each site. Conditional on the coloring, the two tapes are independent, and their color readings have at most $K^s$ possible values. Thus they agree with probability at least $e^{-sL}$. The chance that their signed difference uses fewer than $v/3$ sites is at most $e^{-v/18}$ by the binomial tail bound. Taking $\gamma$ small, and increasing the absolute stopping threshold if necessary, leaves at least $e^{-sL}/2$ joint probability. Averaging over the signed difference gives a particular return using $u\ge v/3$ sites for which the probability of colorwise zero is at least $e^{-sL}/2$.

Remove these $u$ sites and repeat. On each selected part of this construction restrict the $b$-coloring to its first $s\le b$ labels. Its probability of return is then at least $(s/b)^u e^{-sL}/2$. These events use disjoint sites, so their product bounds the probability for the union word. The successive residual sizes satisfy $\sum v\le3N$, and $s\ge\gamma v/(2L)$ at each step. Moreover

```math
   \sum u\ln(N/v)\le \int_0^N\ln(N/x)\,dx=N,
```

by integrating over the intervals $[v-u,v]$. Summing the logarithmic costs proves (1). The remaining mask at termination has size $O(L)$.

## Enforcing exact balance without changing the exponent

For the native list at $\beta$, take a finite width $N$ sufficiently large at each fixed source that $h\le 2H$ by the box bound. For $T\to\infty$ we can apply the finite construction either with its actual $L$, when $bh\ge1$, or with the upper budget $L=2NH$ directly. The proof uses only an upper budget. We get a fixed signed template with $m_0/N\ge1-O(H)$ and log cost per occupied site at most $\ln T+C'$.

Place this template on $kb$ successive disjoint translates, in $b$ batches of $k$ copies. Independent colorings that return to zero in each copy have probability $\Pr(X=0)^{kb}$. Conditional on those events the copies are independent and their color-count laws are invariant under permutations of the labels. In a single batch a most likely vector of color counts has conditional probability at least $(km_0+1)^{-b}$. In each of the $b$ batches prescribe a different cyclic permutation of this vector. The total count of **every** color is then exactly $km_0$. The additional cost is at most $b^2\ln(km_0+1)=o_k(kbm_0)$ at fixed template and $b$. Conditional on uniform exact balance, the probability of zero is at least the joint probability just obtained. For $k>1$ every color occupies more sites than fit in one copy, so it has a proper nonempty zero subsum in a copy.

At physical width $n$ take $k=\lfloor n/(bN)\rfloor$ and omit the remaining fewer than $bN$ sites. The resulting mask has $m=kbm_0$, and the permutation code applies to its balanced colorings. This proves the two assertions for the same word. The statements at reducing primes follow from the fixed-source norm bound above. They describe what would happen along a near-one Salem family should one exist; they do not assert existence of such a family.
