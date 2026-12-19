# Prescribing the actual middle coefficients on a full interval

A short random translation makes the entropy estimate on **each** row uniform over all projections on an interior interval. This lets us prescribe the actual coefficients modulo a growing power of two, with no polynomial reduction, and combine independent rows without a loss from repeated row indices.

## The binary replacement theorem

Let $x$ be a nonzero multiplier at a prime $p$. Let $b$ be the Shannon entropy in nats of a fair binary sum on the first $N$ powers, divided by $N$. Take integers $d\to\infty$ with $N/d\to\infty$. Take two independent fair binary words supported respectively on

~~~math
                       [-N-d,-d),\qquad [2d,2d+N).
~~~

All intervals of exponents here refer to integers. Negative powers use the inverse of the multiplier. Write $m=2^r$ with $r\ge1$, and let $L$ be a power of two. Fix

~~~math
         0<\gamma<\log_2(1+\log_2(3/2)).
~~~

Suppose $r^2 L m b=o(1)$. For an appropriate constant $C_\gamma$ put

~~~math
        s=\max(1,\lceil C_\gamma r^2 L m b d\rceil),\qquad
                       I=[s,d-s).
~~~

**Theorem.** With probability at least $1-C_\gamma r d\exp(-c_\gamma L^\gamma)$ the same starting words have the following property for **every** request $y\in(\mathbb Z/m\mathbb Z)^I$. Each outside word can be replaced by a binary word on its original interval so that both readings increase by the same $z(x)$, where

~~~math
 \boxed{\begin{gathered}
                z(X)=\sum_{i=0}^{d-1}z_i X^i,\qquad
                    |z_i|\le rL(m-1),
                        \\ z_i\equiv y_i\pmod m\quad(i\in I).
 \end{gathered}}                                                       \tag{1}
~~~

The replacements may depend on the request. The only uncontrolled residues among the $d$ coefficients are the first and last $s$. The theorem holds without an order condition or an algebraic lift.

**Application to the entropy minimizers.** Use $n=2^j$, $N=2n$, a minimizing prime and multiplier at bit length $4n^2$ as in the [Abel test](an-abel-test-counting-runs-of-missing-short-fibers.md#the-coefficient), and the degree $d$ of its lifted unit. Suppose $b=O((\ln j/j)^3)$, as would follow under failure of uniform growth with finite limsup at the original squared-logarithm Abel scale. Then $N/d\to\infty$ since $d\ln2\le Nb$. The degree tends to infinity since the log measure tends to zero by the [prefix slope argument](longer-gaps-from-the-slope-of-a-short-prefix.md#an-upper-bound-at-every-short-prefix) and only finitely many monic polynomials have bounded degree and bounded measure.

For example take $\gamma=33/50$, let $L$ be the least power of two at least $j^{31/20}$, and take $m$ the greatest power of two at most $j^{7/5}$. Then

~~~math
 \begin{aligned}
       s/d &\ll 1/d+(\ln j)^5 j^{-1/20}=o(1),
       \\ \Pr(\text{all requests in (1) are possible})
              &\ge1-\exp(-c j^{1023/1000}).
 \end{aligned}                                                         \tag{2}
~~~

Indeed $L^\gamma\ge j^{1023/1000}$ while $\ln d=O(j)$. Both equalities of displacements lift to the unit by the [norm argument](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#returning-to-the-two-outside-words) since $rLm$ is polynomial in $j$. Since the degree of $z$ is below $d$, its coefficients are exactly the power basis coordinates of the displacement. In particular representatives for different requests give distinct displacements even in the prime field, by the same norm bound applied to their differences.

In general any fixed exponent below $3-1/\log_2(1+\log_2(3/2))$ is allowed in place of $7/5$, by choosing the exponent of $L$ just above $1/\gamma$. The [ideal theorem](full-ideals-of-binary-changes-modulo-growing-powers-of-two.md) has a different advantage, giving an entire invariant subgroup of displacements. Here we specify the interval in advance and shorten the representatives to degree below $d$.

## Two entropy estimates

For the rest of the proof measure entropy in bits. For a random probability law on a binary vector space, draw a sample $X$ from that law and let $J$ include the law and any indices defining it. Say the row has projection bound $\theta$ if every rank-$`h`$ linear observation of $X$ has conditional entropy at least $(1-\theta)h$ given $J$.

### Translation on an ordinary interval

Take a random law on binary words $X$ of length $w=d-s$, with

~~~math
                         w-\mathsf H(X\mid J)\le D .
~~~

Independently choose $t$ uniform in $`\{0,\ldots,s\}`$ and translate this word by $t$. It covers $I$ at every choice. The restriction of the translate to $I$, revealing $t$ along with $J$, has projection bound $D/(s+1)$.

Indeed put $f_i=1-\mathsf H(X_i\mid X_0,\ldots,X_{i-1},J)$, so $f_i\ge0$ and $\sum_i f_i\le D$. Put any rank-$`h`$ system on $I$ in echelon form with distinct **last** nonzero coordinates $i_1<\cdots<i_h$. At shift $t$ the deficit of the system is at most $\sum_l f_{i_l-t}$. To see this, take the equations in that order. Conditioning on all strictly earlier bits can only reduce the entropy of the next answer, which after that conditioning has the entropy of its pivot bit. Average over $t$. For each pivot the sum over shifts is bounded by $D$, proving the claim.

### Convolving independent rows with individual bounds

On a binary vector space of dimension $k$, suppose $L$ independent random laws each have projection bound $\theta_0$ for a sufficiently small constant depending on $\gamma$. They can all be different. Then

~~~math
       \mathbb E\big[k-\mathsf H(\nu_1*\cdots *\nu_L)\big]
                           \le k\exp(-c_\gamma L^\gamma).              \tag{3}
~~~

Here the convolution and entropy are computed after realizing the laws. For the proof take $a=2^\gamma-1$ in the [power estimate (2)](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#a-convolution-theorem-for-random-laws). Given two such laws with bound $\theta$, form the equal mixture of their indexed families, keeping the choice of family in the index. On any rank-$`h`$ projection, the mixture still has projection bound $\theta$ on that projection and all further projections. Hence the expected deficit after two independent samples of laws from the mixture are convolved is at most $C_a\theta^{1+a} h$. The two samples come from different families with probability $1/2$ and all deficits are nonnegative. Thus the convolution of our two independent rows has projection bound $2C_a\theta^{1+a}$.

Pair disjoint rows and repeat. The new rows remain independent at each stage. Starting sufficiently small, the bound after $\log_2 L$ rounds is at most $\exp(-c_\gamma L^\gamma)$ since $1+a=2^\gamma$. This proves (3). In particular with failure probability at most its right side, the support of the convolution exceeds half the points of the space. Otherwise the entropy deficit is at least one. Differences of points in such a support cover the entire space.

## Producing the rows from the outside bits

Take $2rL$ candidate rows, each using $m-1$ pairs of colors. Assign each chunk

~~~math
            [2di,2di+d),\qquad 2\le |i|\le\lfloor N/(2d)\rfloor-1
~~~

independently and uniformly to one of the $4rL(m-1)$ colors. Each chunk carries fresh independent fair bits. In a pair of colors take a fair auxiliary word of width $w=d-s$ starting at zero for the first color, and its complement for the second. In each color record its two outside readings, each with the reading of its auxiliary word added. Let $F$ be the family of auxiliary words feasible in the first color with their complements in the second, preserving the four observations by changing bits on the corresponding chunks.

The [chunk thinning calculation](prescribing-chosen-residues-with-disjoint-binary-replacements.md#independent-rows-with-room-for-translations) gives

~~~math
                      \mathbb E(w-\log_2|F|)\ll r L m d b .
~~~

Indeed the calculation uses only $w\le d$ and $N/d\to\infty$. Each of the four observations costs at most a constant times the number of colors times $db$ in information, and the observations are conditionally independent given the coloring and auxiliary word. The auxiliary word conditional on the observations has entropy at most the expected logarithm of $|F|$.

In each row take the ordinary sumset of the $m-1$ feasible families. It lies in $`\{0,\ldots,m-1\}^w`$. Take the uniform law on this sumset. By the [binary sumset estimate](../2026-12-18/quadratic-entropy-loss-for-integer-sums-and-short-shifts-at-every-small-modulus.md#sums-of-different-binary-families), the expected deficit from $rw$ bits is at most a constant times $r$ times the mean deficit of the binary families. Thus we can fix a coloring for which at least $rL$ of the rows individually have expected deficit at most

~~~math
                       D=C_1 r^2 L m d b .                            \tag{4}
~~~

Here $C_1$ is absolute. Indeed first fix a coloring attaining the bound on the average, then discard at most half the rows by doubling that bound. The retained rows are independent because the colors are now fixed and the bits and auxiliary words are independent across rows.

Every difference of two support points of a row gives a common outside change, with the unshifted coefficients equal to that difference as integers. In each color pair use one feasible word $u$ for the first color and the complement of a second feasible word $u'$ for the second color. The sum of the two auxiliary readings decreases by the reading of $u'-u$. This is the increase on each outside block. Add across pairs using decompositions of the two support points. This is the [paired color construction](a-common-exceptional-quotient-for-binary-changes.md#the-independent-row-laws).

## Prescribing the digits successively

Separate the retained rows into $r$ groups of $L$, numbered $0\le l<r$. In group $l$, sample the lower $l$ binary digits of every entry of the row from its realized law. Condition on these values and use the induced law of digit $l$ as a binary row. By the entropy chain rule, revealing these digits and the initial row data leaves the expected deficit of digit $l$ at most $D$, since the sum of all the digit deficits is the full deficit in (4).

Independently translate every row, including all its outside chunks, by a uniform amount from $0$ through $s$. The chunks stay disjoint inside the two outside intervals, since $s<d/2$ eventually. Move the sampled bits with them and fill unused places with fresh fair bits. Conditional on the shifts, the outside words still have their required independent fair law.

By the translation argument on $I$ the projection bound for each resulting digit row is $D/(s+1)\le\theta_0$, choosing $C_\gamma$ large enough. Apply (3) to each group and use the union bound. Except with probability at most $r d\exp(-c_\gamma L^\gamma)$, every group covers its entire binary target space on $I$ by differences.

For a request $y$ start with digit zero. At step $l$ ask for the residual digit of $y$ after subtracting the earlier integer changes, including all carries. Choose the differences given by group $l$ and lift both support points of each row to actual digit words in its sumset, with the same sampled lower digits on **all** sites. Their difference is divisible by $2^l$ coordinatewise, and after division its parity is the chosen difference at digit $l$. Thus the earlier digits stay fixed. The disjoint chunks realize all changes together by one replacement on each side. Every row contributes at most $m-1$ per site and its support after translation is inside $[0,d)$, proving (1). The auxiliary choices witness existence, so forgetting them preserves the lower probability bound for the starting words.

The uncontrolled edge coefficients and the multiples of $m$ in the controlled interval remain relevant to an exact integer prescription. This theorem alone does not establish uniform growth.
