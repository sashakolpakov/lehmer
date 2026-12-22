# The exact cost of splitting a complementary signing into colours

Give each position $i$ of $F=[0,n)\cap\mathbb Z$ an independent uniform colour in $`[q]=\{1,\ldots,q\}`$ and an independent fair sign. Use columns $`v_i=(\alpha^i,1)`$. Write $`Z_q(F)`$ for the probability of

~~~math
             \sum_{i:\,c_i=j}\sigma_i v_i=0
                         \quad(1\le j\le q).
~~~

All positions are used. Empty colours are allowed. For $q=1$ this counts [complementary pairs](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#a-finite-test-using-the-constant-term-alone) divided by $2^n$.

## A change of rate at one

Let $\alpha$ run through nontorsion algebraic units with $H=\ln M(\alpha)\to0$ for which no two distinct conjugates have quotient a root of unity. This includes [strict degree records](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums). Let $d$ and $P$ be the degree and minimal polynomial of the current unit. Take any sufficiently long $n$ satisfying

~~~math
       (X-1)\overline P\mid 1+X+\cdots+X^{n-1}
                                  \quad\text{over }\mathbb F_2.       \tag{1}
~~~

The threshold may depend on the unit. Every sufficiently large factorial works by taking a multiple of the order of $X$ modulo $(X-1)^2\overline P$. For integers $q$ with $qH\to u\in(0,\infty)$,

~~~math
 \boxed{\displaystyle
     -\frac1n\ln Z_q(F)\longrightarrow
     \Phi(u)=
        \begin{cases}
             u&0\lt u\le1,
             \\ 1+\ln u&u\ge1 .
        \end{cases}}                                                \tag{2}
~~~

There is a second version. **Fix every sign in advance**, arbitrarily. With just the colours random, let $`L_q`$ be the largest probability of any prescribed vector of $q$ sums, including the counts. Then $`-n^{-1}\ln L_q\to\Phi(u)`$ uniformly in the signs, even without (1). The same limit holds if the counts are discarded. All assertions transfer to reductions to an $n$-bit prime with columns $(x^i,1)$, keeping counts over the integers.

For an interpretation of the second branch, one can use just $\lfloor 1/H\rfloor$ colours out of $q$ when $qH>1$. The cost per position of this restriction tends to $\ln u$. One unit of cost remains for the sums. The upper bound on probability below proves that unrestricted colourings cannot improve this total by a fixed amount. Obtaining the **zero** target with full coverage requires a separate argument.

## A finite upper bound for any target

Let $`v_i`$ be arbitrary columns in a finitely generated abelian group $G$. Denote by $M$ the number of distinct subset sums and by $\chi$ a Haar character. Put

~~~math
 b(s)=\frac1n\ln\mathbb E_\chi
            \exp\left(s\sum_{i\in F}\Re\chi(v_i)\right).
~~~

Use any fixed signs. If $\delta>0$ and $M e^{-n\delta^2/4}\le1/2$, then for every $t>0$,

~~~math
 \frac1n\ln L_q
 \le -1-\ln t+4t\delta
          +\lceil\delta^{-2}\rceil\frac{\ln(2M)}n+q b(t/q).         \tag{3}
~~~

The cost of choosing approximations in this bound is independent of the number of colours. The same upper bound applies after randomizing the signs.

Put $`z(\chi)=(\chi(v_i))_i`$ and use normalized Euclidean distance on complex $n$-vectors. There is a $\delta$-net among the $z(\chi)$ of size at most $2M$. Indeed associate to $\chi$ the unit vector

~~~math
       2^{-n/2}\left(\chi\left(\sum_{i\in A}v_i\right)\right)_{A\subseteq F}.
~~~

All such vectors lie in a common subspace of dimension at most $M$. For two phases at distance at least $\delta$ the squared absolute inner product is

~~~math
    \prod_i\left(1-\frac{|z_i-z'_i|^2}{4}\right)
                  \le e^{-n\delta^2/4}.
~~~

For a separated family of size $D$, Cauchy applied to the Gram eigenvalues gives $D^2\le M(D+D^2e^{-n\delta^2/4})$. Take a maximal separated family.

By Fourier inversion the probability of any target is bounded by the integral of $`\prod_i |y_i|`$ for

~~~math
                 y_i=q^{-1}\sum_{j=1}^q\chi_j(v_i),
~~~

where the characters are independent. The signs only conjugate some factors. Every such $y$ lies within $2\delta$ of an average of $m=\lceil\delta^{-2}\rceil$ net points. Sampling $m$ summands of the average with replacement gives expected squared distance at most $1/m$, then round each to the net. Take coordinatewise unit phases $`a_i`$ of each candidate average, using one for zero coordinates. For at least one of these $(2M)^m$ or fewer choices,

~~~math
                \sum_i|y_i|\le \sum_i\Re(\overline{a_i}y_i)+4n\delta.
~~~

This follows by comparing both sides to the sum of moduli of the approximating average. Use the arithmetic-geometric mean inequality followed by $\ln s\le ts-1-\ln t$. Sum the resulting exponential bound over the choices of $a$. For each character the integral of $`\exp((t/q)\sum_i\Re(\overline{a_i}\chi(v_i)))`$ is at most $\exp(n b(t/q))$. Indeed in the absolutely convergent exponential expansion, taking absolute values after integration drops the phases $`a_i`$. Independence proves (3).

## The largest atom

Take $n$ so large at each unit that $(d+1)\ln(6n)\le nH^3$. For our columns,

~~~math
                \ln M\le nH+(d+1)\ln(6n).                            \tag{4}
~~~

Indeed in each embedding $z$ the subset sums have modulus at most $`n\max(1,|z|)^n`$. Divide each real coordinate into intervals of length $1/2$ and do this for both components at each complex place. If two sums are in the same box, their difference has absolute norm less than one, so they coincide. Multiplying the interval counts and allowing $n+1$ possible counts gives (4).

By positive Fourier coefficients, dropping the count constraint and using supermultiplicativity gives $`b(s)\le P_\alpha(s)`$, the [limiting pressure](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) of the unaugmented powers. We use only $`P_\alpha(H)=o(H)`$ and its Lipschitz constant one. Take $\delta=H^{1/3}$ and $t=\max(1,qH)$ in (3). Then

~~~math
          q b(t/q)\le qP_\alpha(H)+(t-qH)_+
                             \le (t-qH)_++o(1).
~~~

Substitution gives $`n^{-1}\ln L_q\le-\Phi(u)+o(1)`$ and the same upper bound for $`Z_q(F)`$.

For fixed signs restrict the assignments to the first $\ell=\min(q,\lfloor 1/H\rfloor)$ colours. Each signed subset sum belongs to a fixed translate of the ordinary subset sums by complementing bits on negative sites. The last of these $\ell$ sums is determined by the others. Consequently

~~~math
                    L_q\ge(\ell/q)^n M^{-(\ell-1)}.
~~~

This proves the matching limit for $`L_q`$ by (4).

## Merging colours without rounding their number up

For a finite sublist $J$ in a group without two-torsion put $`w(J)=Z_1(J)`$ and $`B_s(J)=\mathbb E_{A\subseteq J} w(A)`$ for independent retention with probability $s$. For any $q\ge2$ and $`k=\lceil\log_2q\rceil`$,

~~~math
           \boxed{\displaystyle
           Z_q(J)\ge\frac{w(J)^{2^k}}{B_{1/q}(J)^{2^k-q}}.}         \tag{5}
~~~

In fact $`Z_2(J)=w(J)^2`$. To see the more general mechanism, take a signing of $U$ and flip each sign independently with probability $\lambda$. Both signings return precisely when the flipped and unflipped parts return separately, by addition and subtraction. With $f$ the indicator of return on the sign cube and $\widehat f$ its normalized Walsh coefficients this gives

~~~math
 \mathbb E_{A\subseteq U,\lambda} w(A)w(U\setminus A)
       =\sum_{S\subseteq U}\widehat f(S)^2(1-2\lambda)^{|S|}
       \ge w(U)^2.
~~~

Indeed flipping acts diagonally on the products of signs, and global negation eliminates odd degrees. Equality holds at $\lambda=1/2$.

Start with equal colour probabilities and merge disjoint pairs, leaving a smallest colour unpaired if the number is odd. Conditional on the merged assignment, the splits are independent with the biases given by the old probabilities. Let $W$ be the product of the $w$ values of the merged pairs, and $V$ the $w$ value of the unpaired colour or one if absent. The probabilities before and after merging satisfy

~~~math
         Z_{\rm before}\ge\mathbb E[W^2V]
                \ge\frac{(\mathbb E[WV])^2}{\mathbb E V}
                =\frac{Z_{\rm after}^2}{\mathbb E V}.
~~~

When the number is odd and greater than one, the unpaired probability $s$ lies between $1/q$ and $1/3$. Then $`\mathbb E V=B_s(J)\le B_{1/q}(J)`$ since the factors $`1-s+s\Re\chi(v_i)`$ in its Fourier integral are nonnegative and decreasing up to $s=1/2$. After $k$ rounds there is one colour. The denominator exponent is $`\sum_{j=0}^{k-1}2^j(2m_{j+1}-m_j)=2^k-q`$ with $`m_j=\lceil q/2^j\rceil`$. This proves (5).

## A fixed set that suffices for completion

There is a set $R\subseteq F$ of size $`\le160Hn+O_\alpha(1)`$ with the following property. Every $U$ containing $R$ and satisfying

~~~math
             (X-1)\overline P\mid \sum_{i\in U}X^i
                                  \quad\text{over }\mathbb F_2       \tag{6}
~~~

admits at least one balanced signing. This version permits arbitrary omissions outside $R$.

Here are the details needed to adapt the [reserved progression construction](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#reserving-a-small-fraction-of-the-positions). Work at sufficiently small $H$, center the indices at $\lfloor n/2\rfloor$ and choose a power of two $a$ with $`1/160<aH\le1/80`$. All positive powers of $\alpha$ have the same degree by hypothesis. Thus the field index in that construction is one. Include in $R$ all of the following sites in centered coordinates.

* Include the entire progression $a\mathbb Z$ in the word. It gives the approximation box (5) of the cited construction, with bounded error in all embeddings and the count.
* Include its two fixed finite sets of even and odd correction sites. The odd sites start at their baseline signs. The even sites may overlap the approximation progression and may be changed after approximation.
* On each remaining residue class modulo $a$ include a fixed number of sites at **both** ends of that progression.

The end pieces are intact. Choose the number and their signs by the [zero-input approximation at both ends](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#counting-the-choices-outside-the-reserved-set) at $\alpha^a$ and its inverse. The geometric bound on the remaining contribution at each nonneutral place holds even with arbitrary omissions, since it sums absolute values. Among the surviving sites outside the progression and the fixed baseline and end pieces, choose independent fair signs. At the neutral places and for the count the random contribution has second moment at most $n$ in each coordinate. The fixed contributions there are bounded in terms of $\alpha$. Thus some choice leaves a target inside the approximation box, whose neutral and count radii grow linearly. Approximate on the intact progression. Condition (6) puts the half residual in the integral group of the cited construction, so the two finite corrections apply unchanged. These are all the places where availability was used. This proves the assertion.

## Recovering a nearly full set from a polynomial

Remove $R$, enlarging the threshold so $`|R|\le161Hn`$. Write $D=F\setminus R$, $`N=|D|`$ and

~~~math
    A(z)=\sum_{J\subseteq D} z^{|J|}(1-z)^{N-|J|}w(J)
                  =\mathbb E_\chi\prod_{i\in D}(1-z+z\Re\chi(v_i)).
~~~

At $1/2$ this is the collision probability of two fair binary words on $D$, hence at least $1/M$. We claim that for some $J\subseteq D$,

~~~math
            n-|J|=O(nH^{1/4}),\qquad
            \ln w(J)\ge -nH-O(nH^{5/4}).                           \tag{7}
~~~

On $`|z-5/8|\le3/8`$ we have

~~~math
                  |A(z)|\le \exp(-nH+C nH^2).                      \tag{8}
~~~

Indeed the [complex disk estimate](../2026-12-20/a-complex-disk-for-balanced-signings-near-the-full-size.md#a-uniform-upper-bound-on-a-disk) majorizes each factor by $`\exp(-\sin^2\theta_i/8)`$ with $`\chi(v_i)=e^{i\theta_i}`$. Drop the count by positive Fourier coefficients and double the remaining Haar character. The [truncated Gaussian bound](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) applies in increasing order on $D$. Deleting predecessors can only increase each log Gram increment, since the minimum squared norm of representation by predecessors increases weakly, with infinity for an empty feasible set. Thus the same bound is $\exp(-NH+C N\sqrt H e^{-1/(16H)})$, proving (8).

Take $\rho=H^{1/4}$ and $r=3/8-\rho$. On the circle $z=5/8+r e^{i\theta}$, the Poisson kernel seen from $1/2$ is bounded below by an absolute positive constant for small $H$. By subharmonicity of $`\ln|A|`$, the average of the nonnegative deficit in (8) there is $O(nH^2)$, using (4) at $1/2$. In particular at some $`|\theta|\le H^{3/4}`$,

~~~math
                        \ln|A(z)|\ge -nH-O(nH^{5/4}).
~~~

The key point for transferring back to positive coefficients is quadratic dependence on the angle. We have $`|z|\le1-\rho`$ and $`|1-z|^2\le\rho^2+C\theta^2`$. Consequently

~~~math
          1\le s=|z|+|1-z|\le1+C\theta^2/\rho\le1+C H^{5/4}.
~~~

Putting $`p_0=|z|/s`$ gives $`|A(z)|\le s^N A(p_0)`$ and $`1-p_0\le2\rho`$. The binomial probability of omitting more than $4\rho n$ sites of $D$ is at most $e^{-c\rho n}$ by the exponential moment bound. Since $w\le1$, dropping these terms leaves at least half the lower bound on $`A(p_0)`$ for small $H$. Some remaining $J$ satisfies (7).

## Paying for every colour and every site

Take this $J$ and put $\ell=\min(q-1,\lfloor1/H\rfloor)$. For small $H$ we have $\ell\ge2$ and $H\le1/\ell\le1/2$. Monotonicity and $1-y\le e^{-y}$ give

~~~math
 \begin{aligned}
    B_{1/\ell}(J)
       &\le B_H(J)\le\mathbb E_\chi
          \exp\left(-H\sum_{i\in J}(1-\Re\chi(v_i))\right)
       \\ &\le \exp(2H|F\setminus J|-nH+nP_\alpha(H))
           =\exp(-nH+o(nH)).
 \end{aligned}
~~~

Inequality (5) with $\ell$ colours and (7) now give $`\ln Z_\ell(J)\ge-\ell nH-o(n)`$, since $`2^{\lceil\log_2\ell\rceil}\le2\ell`$. This is where keeping the odd colour in (5) matters.

A return on $J$ implies (6) for $J$ by reduction modulo two. Subtracting from (1) gives (6) for $U=F\setminus J$. This set contains $R$, so fix one balanced signing on $U$. Use colour $q$ there, with the first $\ell$ colours on $J$. Then

~~~math
             Z_q(F)\ge (\ell/q)^{|J|}(2q)^{-|U|} Z_\ell(J).
~~~

Here $`|U|\ln(2q)=o(n)`$, $\ell H\to\min(u,1)$ and $\ln(q/\ell)\to\max(0,\ln u)$. This completes (2).

Finally take a reduction $\alpha\mapsto x$ at an $n$-bit prime $p$. The absolute norm of any nonzero sum with coefficients in $`\{0,\pm1\}`$ on these positions is at most $`n^d e^{nH}<p`$ at the lengths used here. Thus all the returns transfer in both directions. Equality between two outputs for the **same** fixed signing also tests only coefficients in $`\{0,\pm1\}`$ in each colour. Hence all the atom sizes in the fixed-sign version transfer as well.

## All integer moments of the number of signings

For a colouring $c$ put

~~~math
      W(c)=\prod_{j=1}^q w(c^{-1}(j)).
~~~

It is the proportion of signings which work for that colouring. For every fixed positive integer $s$, in the regime of (2),

~~~math
       \boxed{\displaystyle
             -\frac1n\ln\mathbb E_c W(c)^s\longrightarrow\Phi(su).} \tag{9}
~~~

For $s=2$ the identity $`\mathbb E W^2=Z_{2q}(F)`$ is exact. Indeed by the equal split identity on each colour, the two independent signings split its positions into two colours with one signing each. For larger $s$ we can compare exponential rates by integrating over independent characters in groups of $s$.

For the upper bound on the moment use $s$ independent signings of the same colouring. The integrand becomes a product over sites of

~~~math
       y_i=\frac1q\sum_{j=1}^q\prod_{h=1}^s\Re\chi_{jh}(v_i)
           =\frac1{q2^s}\sum_{j=1}^q\sum_{\epsilon\in\{-1,1\}^s}
                            \prod_{h=1}^s\chi_{jh}(v_i)^{\epsilon_h}.
~~~

Each vector in the last average is a phase vector for a single character. Hence the same net and approximation proof as for (3) applies. To estimate the exponential integral for one colour, fix an invertible real $s$ by $s$ matrix of signs. Such rows can be chosen since the sign vectors span the space, by subtracting two differing in one entry. Multiply its columns independently by fair signs. Every row is individually uniform, so the average over all $\epsilon$ is the expectation of the average over the $s$ rows. Apply convexity of the exponential to take this extra expectation outside the integral.

For any resulting matrix the $s$ products of characters indexed by its rows are independent Haar characters on the lattice dual. Indeed the integer matrix of nonzero determinant gives a surjection of the product torus onto itself by lifting to real coordinates. Thus the exponential moment for each colour is at most $\exp(ns b(t/(qs)))$, with $b$ as in (3). We work before reduction here. The upper bound on $n^{-1}\ln\mathbb E W^s$ is therefore the right side of (3) with $q$ replaced by $qs$. Take $t=\max(1,qsH)$.

For the reverse bound use only $\ell=\min(q,\lfloor 1/(sH)\rfloor)$ colours. Jensen gives

~~~math
                    \mathbb E W^s\ge (\ell/q)^n Z_\ell(F)^s .
~~~

Now $\ell H\to\min(u,1/s)$. Equation (2) proves (9), including the logarithmic branch.

## A single coefficient with equal colour sizes

The limit (9) holds also for **uniform colourings with every class of size exactly $n/q$** at every sufficiently large factorial width. This is a coefficient extraction from the homogeneous polynomial

~~~math
           \sum_c W(c)^s \prod_{j=1}^q z_j^{|c^{-1}(j)|}.
~~~

Here $s$ is fixed. At each unit one may require all thresholds simultaneously for $q\le H^{-2}$, a finite list containing the scales under consideration. Write $n=qm$ and take the factorial so large that $m$ is an admissible length satisfying all the preceding size bounds for that unit, and $q\ln(n+1)/m=o(1)$. For example require this last quantity to be at most $H$.

For a uniform unrestricted colouring of width $n$ the probability of the equal class sizes is at least $(n+1)^{-q}$ since the balanced multinomial coefficient is largest. This gives the upper bound on the conditional moment. For the lower bound, at width $m$ choose a single size vector carrying at least $(m+1)^{-q}$ of the unrestricted moment. On the $q$ consecutive blocks use each cyclic permutation of that vector once. Every concatenation has equal total sizes. If each signing works on each block, it works on the entire interval, since shifting multiplies the power sums by a common unit and leaves the counts unchanged. The independent block choices therefore contribute at least

~~~math
             \left((m+1)^{-q}\mathbb E_{c\text{ on }[0,m)}W(c)^s\right)^q
~~~

to the unrestricted moment with the equal sizes imposed. Dividing by the probability of the equal sizes can only increase this. Taking logs proves the asserted conditional rate. Reduction preserves every $W(c)$, so this result also holds at the corresponding primes.

## A finite test by existence at equal sizes

Here is a formulation using only subsets of a prime cycle. At an $n$-bit prime $p$ and a multiplier $x$ of order above $p^{1/3}$ put

~~~math
            g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
             \qquad q=\left\lfloor\frac1{2g}\right\rfloor .
~~~

When $q\ge1$ and $2q\mid n$, draw a uniform ordered partition of the $n$ indices into $q$ equal classes. Write $W$ for the fraction of the $2^n$ signings giving both zero signed count and zero signed sum in every class.

**If uniform exponential growth fails**, for every sufficiently large $j$ there is such an input at $n=j!$, selectable so that as $j\to\infty$,

~~~math
    q\to\infty,\qquad
      \mathbb E W=e^{-n/2+o(n)},\qquad
      \mathbb E W^2=e^{-n+o(n)}.                                    \tag{10}
~~~

In particular, for every fixed $\epsilon>0$ the probability that the partition admits between

~~~math
        \exp((\ln2-1/2-\epsilon)n)
              \quad\text{and}\quad
        \exp((\ln2-1/2+\epsilon)n)
~~~

successful signings is at least $e^{-o(n)}$. Indeed Cauchy gives probability at least $(\mathbb EW)^2/(4\mathbb EW^2)$ of $W\ge\mathbb EW/2$, whereas the upper tail has probability at most $e^{-\epsilon n+o(n)}$ by Markov.

For (10), take strict records with $H\to0$ and [high-order prime reductions](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree) as in the [complementary count criterion](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#a-finite-test-using-the-constant-term-alone). At each unit take every sufficiently large factorial length. Then $g/H\to1$ along these choices. The upper bound is (4) and the lower bound follows from the [bound for the largest ordinary binary atom](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber), at most $\exp(-nH+o(nH))$. The norm estimate preserves the support. Thus $qH\to1/2$, and we can impose $2q\mid n$ simultaneously for all $q\le H^{-2}$. Increase the factorial thresholds to be strictly increasing with the record index and use the last record reached at each $j$. The equal-size version of (9) proves (10).

Consequently uniform exponential growth is equivalent to the following assertion. There exist an integer $Q\ge2$ and $\eta>0$ such that for infinitely many integers $j$, at every such prime and multiplier with $n=j!$, **for every** $q\ge Q$ dividing $n/2$, the probability that every class of an equal partition can be bisected into two subsets of equal sum is at most $e^{-\eta n}$.

Indeed (10) proves sufficiency even if one only tests the indicated $q$ computed from $g$, or counts just partitions in the displayed signing range for a fixed $\epsilon>0$. Conversely uniform growth gives a [dissociated subset](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#the-inverse-estimate) of size at least $cn$ for some absolute $c>0$. With the signs fixed and the colours given off that subset, at most one colouring on the subset can work. Comparing two assignments in any one colour would give a signed relation. Thus with unrestricted independent colours even the union over all signs costs at most $2^n q^{-cn}$. Conditioning on equal sizes costs at most $e^n$, since $n!/(q^n((n/q)!)^q)\ge e^{-n}$. Taking $Q$ large proves necessity. The uniform exponential upper bound for this partition event remains open.
