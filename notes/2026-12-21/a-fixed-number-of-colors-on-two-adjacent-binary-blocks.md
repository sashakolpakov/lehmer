# A fixed number of colors on two adjacent binary blocks

## A finite group inequality with no minimizing input

For a prime $p$ put $n=\lceil\log_2 p\rceil$ and take $x$ of order at least $n$ modulo $p$. Use any positive integer $r$ with $2r\le n$. Count the ordinary subset sums

~~~math
           Y=\left|\left\{\sum_{i=0}^{2r-1}\epsilon_i x^i\bmod p:
                                  \epsilon_i\in\{0,1\}\right\}\right|.
~~~

Color the $2r$ positions with $q$ labeled colors. Let $D_{b,c}$ consist of sums of powers on the positions of color $c$ in block $b$, using coefficients in $`\{-1,0,1\}`$. The two blocks are $[0,r)$ and $[r,2r)$, with the original exponents in both. Empty sets of positions give just zero. Count the common **values**

~~~math
               I_q=\left|\bigcap_{b=1}^2\bigcap_{c=1}^q D_{b,c}\right|.
~~~

Thus every counted residue has $2q$ separate signed representations on disjoint sets of positions. All the sets of positions are fixed before counting any residues.

**Theorem.** Uniform exponential growth of the ordinary subset sums is equivalent to the following assertion.

There exist positive integers $q,r_0$ such that for every eligible $p,x,r$ with $r\ge r_0$ and **every coloring**,

~~~math
                             \boxed{I_q^4\le Y.}
~~~

The same equivalence holds if one asks only that **at least half** the colorings satisfy the inequality. One may also require the same coloring to be repeated in the two blocks, with the fraction then taken over the $q^r$ such colorings.

Here uniform exponential growth means a single $c>0$ giving at least $e^{cn}$ ordinary subset sums of $1,x,\ldots,x^{n-1}$ at every sufficiently large eligible prime and multiplier. There is no requirement in the test that the two blocks themselves attain any extremum. The ordinary counts in the test have no multiplicities.

In fact if uniform growth fails, there is a sequence of inputs with $r\to\infty$ such that for **each fixed** $q$, with probability tending to one over uniform colorings in either version,

~~~math
                 \boxed{\displaystyle
                       I_q=Y^{1/3+o(1)}.}                            \tag{1}
~~~

Thus any fixed exponent strictly between zero and $1/3$ can replace $1/4$ in the criterion. This leaves a concrete open inequality for a fixed number of colors. A bound on a number of colors allowed to increase with $r$ would need further argument.

## The easy direction and a finite estimate

Under uniform growth split the $n$ positions into $\lceil n/(2r)\rceil$ blocks with the last possibly shorter. The number of sums is at most $Y^{\lceil n/(2r)\rceil}$. Hence $\ln Y\ge c r$. One of the first block's colors occurs at most $r/q$ times, so that $\ln I_q\le r(\ln3)/q$. Any $q\ge4(\ln3)/c$ suffices for the stated test.

For the other direction the following elementary inequality will keep track of the common representations. Put $B$ equal to the set of binary sums on $[0,r)$. Let $B_{b,c}$ be the set of binary sums for the corresponding positions of one color in one block. Then

~~~math
 \boxed{\displaystyle
     \frac{\prod_{b,c}|B_{b,c}|}{Y\,|B-B|^{2q-2}}
                   \le I_q\le\frac{|B+B-B|^2}{Y}.}                   \tag{2}
~~~

The upper bound follows from the [injection for the two full blocks](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#locating-the-first-crossing). For the lower bound take one value $z_{b,c}$ from each $B_{b,c}$. Record $z_{1,1}+z_{2,1}$ and all $z_{b,c}-z_{b,1}$ for $c>1$. There are at most $`Y\,|B-B|^{2q-2}`$ possible records. In a fiber subtract a fixed tuple from the others, including itself. The resulting differences all agree in the first block and are the negatives of this same value in the second block. The signed sets are symmetric. The common value distinguishes all the tuples, so the fiber has size at most $I_q$.

This is a version of the [common signed returns argument](../2026-12-19/common-signed-returns-after-splitting-every-group-of-sites.md#the-finite-statement) in which the two blocks may use different partitions. The prefix estimate below makes the exponent relative to the entire ordinary count a fixed constant.

## Why almost all colorings preserve the exponent

Assume uniform growth fails. Use the [first crossing theorem (1)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#a-prediction-from-two-ordinary-counts), with any minimizing pair on the regular dyadic indices there. Use $r=\lfloor w/2\rfloor$ where $w$ is the first crossing. In particular $r\to\infty$ and $2r\le n$. Write $F=\ln|B|$. The endpoint and the fixed digit extension in [equation (9)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#locating-the-first-crossing) give

~~~math
       \ln Y=(3/2+o(1))F,\qquad
             \ln|B-B|\sim \ln|B+B-B|\sim F .                        \tag{3}
~~~

Changing $w$ by one costs at most $\ln2$ on the binary word. The two enlarged sets are translates of the sums with digits up to two and three respectively. Also $F\to\infty$.

For a single color in one block we claim

~~~math
                    \mathbb E\ln|B_{b,c}|=(1-o(1))F                   \tag{4}
~~~

for each fixed $q$. The sites retained in that block are independent with probability $1/q$ each. Multiplying by a common nonzero residue leaves the count unchanged. In the notation of (4)–(5) of the prefix proof, the full block of length $r$ has lattice cost $C(r)=(1+o(1))F$ at $\lambda=\sqrt H\to0$. Indeed (5) there gives the lower bound at $a=1/2$ and (4) there gives the upper bound. The [random deletion estimate (5)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) with parameter $\lambda$ and retention $1/q$ bounds the expected negative log of the mean absolute Fourier coefficient below by $(1-o(1))C(r)$. This quantity on each mask is at most the negative log of its largest atom by Fourier inversion and hence at most its log support. This proves (4).

Each deficit $F-\ln|B_{b,c}|$ is nonnegative, so their sum is $o(F)$ in probability by Markov's inequality. This uses no independence between the different masks. Substituting into (2) gives

~~~math
       \ln I_q=2F-\ln Y+o(F)=(1/3+o(1))\ln Y
~~~

in probability, as claimed. In particular the fraction satisfying $I_q^4\le Y$ tends to zero. The same sequence of primes, multipliers and lengths works for every fixed number of colors.

## A single Abel limit for each palette

At each $j$ use the minimizing pair of the prefix theorem with $n=2^j$. Put $r=\lfloor w/2\rfloor$ and let $P_j(q)$ be the fraction of colorings satisfying $I_q^4\le Y$. If $r=0$ set $P_j(q)=1$. One may use either coloring convention. Uniform exponential growth is equivalent to

~~~math
              \boxed{\displaystyle
       \exists q\ge1:\quad
        \limsup_{z\uparrow1}(1-z)\sum_{j\ge1}P_j(q)z^j>0.}           \tag{5}
~~~

Ignore finitely many initial choices if necessary. Under growth the same elementary bound gives $P_j(q)=1$ eventually for some fixed $q$, even when $r$ is bounded. Under failure the probabilities tend to zero for each fixed $q$ off a set of indices of density zero, so their Cesàro means vanish. Summation by parts gives Abel limit zero as well. In particular the positive direction would follow from any fixed positive lower bound for the fraction on a set of indices of positive upper density. To see this directly use $z=e^{-1/J}$ along the corresponding prefix lengths $J$ in (5).
