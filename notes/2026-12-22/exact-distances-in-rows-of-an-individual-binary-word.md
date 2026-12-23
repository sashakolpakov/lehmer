# Exact distances in rows of an individual binary word

## A test without a random mask

Take $`n=\lceil\log_2p\rceil`$, $x$ of order greater than $p^{1/3}$ modulo the prime $p$, and $n/2\le qL\le n$. Write $N=qL$ and use the rows $a+q[0,L)$, $0\le a\lt q$. For a word $`X\in\{0,1\}^N`$ put $`[X]=\sum_{i\lt N}X_i x^i\bmod p`$. The distance $`d_R(X,Y)`$ is the number of rows where the two binary strings differ. Set

~~~math
   j=\lfloor q/8\rfloor,\qquad
   D(X)=\#\{Y:[X]=[Y],\ d_R(X,Y)=j\}.
~~~

**Uniform exponential growth is equivalent to the following statement.** For all sufficiently large $L$, all $q\ge16$ and all the inputs above, at least half of the words satisfy

~~~math
                              \boxed{D(X)\le 2^{Lj}.}               \tag{1}
~~~

This compares the number of neighbors with the number of assignments to **one** specified set of $j$ rows. Under growth the bound even holds for every center. Under failure it is exceeded by a factor $e^{\Omega(q)}$ for almost every center at suitable inputs at every sufficiently large bit length. All changes can be confined to **any prescribed consecutive half** of the rows, simultaneously for all such halves.

Here is the easy direction. Under growth there is a set of $\gg n$ positions in $[0,n)$ with distinct ordinary subset sums by the [shattering estimate](../2026-12-20/a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-upper-estimate-under-uniform-growth). Its $2n-1$ translates by shifts from $1-n$ to $n-1$ cover every position in $[0,n)$ equally often. Hence any $Lj$ sites contain $\gg Lj$ positions with distinct subset sums, since translation multiplies the weights by a common nonzero scalar. For a given set of $j$ rows, fixing all the other free bits leaves at most one choice on these positions. Consequently $D(X)\le\binom qj 2^{Lj}e^{-cLj}$, proving (1) for large $L$.

## The count to exponential precision

Take the [long reductions with degree preserved at every power](high-moments-of-rows-at-the-binary-collision-transition.md#the-inputs-and-the-mean) under failure of uniform growth. Use a nontorsion unit $\alpha$ of degree $d$ and log measure $H\to0$. Choose $L$ nearest to $.55/H$, set $\theta=LH$, $`t_0=e^\theta-1`$ and $`z_0=1-e^{-\theta}`$. Thus

~~~math
          .54\le\theta\le .56,\qquad t_0\lt .76,\qquad
                          .41\lt z_0\lt .43
~~~

eventually. As in the [exponential window estimate](random-partitions-of-the-same-binary-words.md#two-partitions-at-one-input) take $`h=\lceil B_0/H\rceil`$ with $`B_0`$ a sufficiently large absolute constant, $h\mid q$, $qL\sim n$, and
$d\ln(6N)/q\le e^{-L^2}$. The equality partition at the prime is the one at $\alpha$.

There is an absolute $c>0$ with the following property. Put $E=q e^{-cL}$. Take **any** family $\mathcal F$ of words giving the same sum with $`|\mathcal F|\ge 2^N e^{-\theta q-E}`$. Let $`D_k^\mathcal F(X)`$ count neighbors of $X$ in this family at row distance $k$.

**Theorem.** Outside a fraction $O(e^{-E/2})$ of the centers in $\mathcal F$, simultaneously for all integers $q/10\le k\le q/2$, one has

~~~math
 \boxed{\displaystyle
    \ln D_k^\mathcal F(X)-L k\ln 2
        =
        \begin{cases}
          -k\ln t_0+O(E),& k\le z_0 q,
          \\ q\mathcal H(k/q)-q\theta+O(E),& k\ge z_0 q ,
        \end{cases}}                                               \tag{2}
~~~

where $\mathcal H(u)=-u\ln u-(1-u)\ln(1-u)$. The upper bound holds at **every** center, even allowing partners from its entire fiber. In the first range the lower bound holds with all changes confined to any interval of $`\lceil k/z_0\rceil`$ rows. This includes a choice within any consecutive half for $k=j$.

By the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget), the total number of readings is at most $\exp(\theta q+qe^{-L^2})$. Thus a uniform word belongs to a family as above except with probability at most $\exp(-E+qe^{-L^2})$, by using the full fibers. As $`t_0\lt .76`$, (2) proves the other direction of (1). The test (1) remains open.

## A pointwise bound for each fixed center

For a set $A$ of rows let $`p_X(A)`$ be the probability of recovering $[X]$ after resampling the bits on those rows independently and uniformly. We claim, uniformly in $X$ and $1/4\le t\le4$,

~~~math
     \ln\sum_A t^{|A|}p_X(A)
             \le q(\ln(1+t)-\theta)_++O(d+qe^{-c_1 L})              \tag{3}
~~~

for some absolute $`c_1>0`$. At the unit, Fourier inversion bounds $`p_X(A)`$ by the Haar average of the product of $`|\cos(\pi y_i)|`$ over the sites in the selected rows, where $`y_i`$ is the phase in turns of a character at $\alpha^i$. The twists from $X$ disappear in absolute value.

Use Hölder on the $h$ classes of row offsets modulo $h$ as in the [original row argument](random-partitions-of-the-same-binary-words.md#the-original-rows). After expanding the $`h`$th power for a single class, let $T$ be the sites in rows of positive orders, in the progression coordinates of stride $h$. A site in a row of order $i$ now has factor $`|\cos(\pi y)|^i`$. For $i\ge2$ use the upper bound $\cos^{2\lfloor i/2\rfloor}(\pi y)$, and for $i=1$ use $(1+\cos^2(\pi y))/2$.

Apply [the moment bound with missing indices (7)](random-partitions-of-the-same-binary-words.md#a-moment-bound-with-the-entire-missing-index-cost) after expanding these last averages. With $B=hH$, this gives an upper bound of the form

~~~math
            \exp\left(-\sum_{s\in T} b_s(T)\right)
                                  \prod_{s\in T} m'_{i(s)} ,
~~~

where $i(s)$ is the order of the row containing $s$ and $`b_s(T)`$ is the cost in that proof, between zero and $1/8$. Indeed dropping a site only increases the costs of the remaining sites. Charge $e^{1/8}$ for each dropped site to restore its original cost. For $i=1$ this allows $`m'_1=(e^{1/8}+3/4)/2\lt .95`$. For $i\ge2$ we can use $`m'_i=3/4`$ below a fixed sufficiently small fraction $a$ of $h$, and $`m'_i=e^{-B}\exp(O_a(e^{-c_a L}))`$ for $i\ge ah$, applying the high order estimate there with cutoff $a/3$.

In particular

~~~math
       \sum_{i=1}^h\binom hi t^i(m'_i)^L
                  \le \exp\big(h(\ln(1+t)-\theta)_+
                                     +O(e^{-c_2 L})\big)
~~~

for some $`c_2>0`$. For the low orders use $.95^L\exp(h(\mathcal H(a)+a\ln4))$ and choose $a$ sufficiently small. For the high orders use $BL=h\theta$. The cost of summing over the positive row sets is exactly the same as in the cited cycle estimate, at most $2^{4d}(1+e^{-L/32})^{q/h}$ in each class. Taking the geometric mean proves (3).

We also use the following bound at the unit on the largest atom of fair bits on **any** set $T'$ of sites,

~~~math
          \max_u\Pr\left(\sum_{i\in T'}X_i\alpha^i=u\right)
                      \le\exp(-|T'|H+O(qe^{-c_3 L})).               \tag{4}
~~~

Apply the same absolute Fourier bound and Hölder by residue classes. Now all orders are $h$. On each class discard the missing-index cost, use the high order estimate, and take the geometric mean over classes. This gives (4) since $N/h\ll q$.

Each partner at distance $k$ contributes at least $(t2^{-L})^k$ to the sum in (3), by resampling exactly the differing rows. Use $`t=t_0`$ below $`z_0q`$ and $t=k/(q-k)$ above it. This proves the upper bound of (2) on taking $c$ sufficiently small.

## A sphere in a large alphabet

Take $m$ rows with alphabet size $Q=2^L$ and $.40\le k/m\le .51$. Change exactly $k$ uniformly chosen rows to independent uniform **different** letters. For large $L$ all eigenvalues of this symmetric Markov operator are at least

~~~math
                              -\exp(-.62m)                            \tag{5}
~~~

for sufficiently large $m$. We give the proof to account for the sign even at odd distances.

In the tensor basis of constants and mean-zero functions on each coordinate, a vector with $i$ mean-zero factors has eigenvalue

~~~math
     \lambda_i=\binom mk^{-1}[z^k](1+z)^{m-i}(1-z/(Q-1))^i .
~~~

Put $r=(Q-1)^{-1}$, $l=m-i$, $y=l-ri$, and $`P_j=j![z^j](1+z)^l(1-rz)^i`$. Logarithmic differentiation gives $`P_0=1`$, $`P_1=y`$ and

~~~math
          P_{j+1}=(y-(1-r)j)P_j-rj(m-j+1)P_{j-1}.
~~~

Thus $`P_k`$ is the characteristic polynomial at $y$ of the symmetric tridiagonal matrix with diagonal $(1-r)j$ for $0\le j\lt k$ and adjacent entries $\sqrt{rj(m-j+1)}$ for $1\le j\lt k$. Its largest eigenvalue is at most $k+2m\sqrt r$ by the row sums. Hence $`P_k\ge0`$ if $l\ge k+3m\sqrt r$.

Otherwise bound the coefficient in absolute value at radius $1/\sqrt r$. The numerator of $`\lambda_i`$ is at most

~~~math
            (1+\sqrt r)^m r^{(k-l)/2}
                \le\exp\big(m\sqrt r(1+\tfrac32\ln(1/r))\big).
~~~

The denominator has log at least $.67m-O(\ln m)$ by the specified range of $k/m$. This proves (5).

## Localizing all changes to one interval

Use $`m=\min(q,\lceil k/z_0\rceil)`$ and choose any interval of $m$ rows. There are $L$ ordinary intervals making up its $mL$ bits. Partition $\mathcal F$ by the outside word. At each of the at most $2L$ cuts the number of possible prefix sums is at most $(6N)^d$ by the [two representations at a cut](exact-hamming-distances-inside-every-large-set-of-equal-words.md#counts-on-an-interval-and-across-its-ends). Consequently the sum over the outside sites has at most $(6N)^{2Ld}$ possibilities. By (4) there are at most

~~~math
         2^{(q-m)L}\exp(-\theta(q-m)+o(E))
~~~

outside words, taking $c$ small enough that $`qe^{-c_3 L}=o(E)`$, and using $Ld\ln(6N)=o(E)$. Thus the fraction of $\mathcal F$ belonging to parts smaller than $Q^m e^{-\theta m-3E}$ is at most $e^{-2E+o(E)}$.

In a remaining part $V$ use the operator $T$ of (5) on the inside words. The hypotheses hold since $m\gg q$ and $k/m$ is between $`z_0-o(1)`$ and $1/2$. Let $B'$ be the set of points of $V$ where $`T\mathbf1_V`$ is below $e^{-\theta m-5E}$ and put $`\rho=|B'|/Q^m`$. Then

~~~math
    \rho^2-e^{-.62m}\rho
        \le\langle\mathbf1_{B'},T\mathbf1_{B'}\rangle
        \le\langle\mathbf1_{B'},T\mathbf1_V\rangle
        \le \rho e^{-\theta m-5E}.
~~~

Since $\theta\le.56$ and $E=o(m)$, this gives $`|B'|/|V|\le2e^{-2E}`$. All other points have at least $\binom mk(Q-1)^k e^{-\theta m-5E}$ partners within this part. The logarithm of this lower bound minus $L k\ln2$ equals

~~~math
                     m(\mathcal H(k/m)-\theta)+O(E)
~~~

by Stirling, since $\ln(q+1)+q2^{-L}=o(E)$. For $`k\le z_0 q`$ use $`\mathcal H(z_0)-\theta=-z_0\ln t_0`$ and $`m=k/z_0+O(1)`$. Otherwise $m=q$. The union bound over at most $q^2$ choices costs $\exp(o(E))$, completing (2).

In particular, for $q/10\le k\le q/8$ the fraction of these neighbors with changes confined to a specified consecutive half is at least $\exp(-O(qe^{-cL}))$. For comparison the fraction of all $k$-sets of changed rows inside that half is at most $2^{-k}$ if we take the floor of $q/2$ rows. This concentration is a necessary consequence of failure. A uniform bound ruling it out for the large counts in (2) would also suffice.
