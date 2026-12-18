# Prime divisors and prescribed residues of determinants of ordinary returns

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $N=2^n$. For $x\in\mathbb F_p$, read a length-$`n`$ binary word as $U(x)$ where $U(T)=\sum_{i<n}u_iT^i$. Let $Y$ be the number of distinct readings. The ordinary integer label $U(2)$ runs exactly once through $0,\dots,N-1$. A returning row consists of two words $(U,V)$ with $U(x)=V(x)$. For two returning rows $(U,V),(W,Z)$ put

~~~math
 D(T)=U(T)Z(T)-V(T)W(T).
~~~

One always has $D(x)=0$ in $\mathbb F_p$. The results below constrain the value of this same integer polynomial at $2$. They hold for all orders of $x$ and at every odd prime.

## Nonzero residues at the original prime

Choose each row independently by sampling two fair words conditioned to return. Let $c_x$ be the unconditional probability that a pair returns. There are $M=N^2c_x\ge N^2/Y$ returning rows, by Cauchy–Schwarz on the endpoint counts. If $b$ is the maximum number of returning rows with any specified pair of labels modulo $p$, divided by $M$, then $b\le4/M$, since $p\le N<2p$. For every $t\in\mathbb F_p^\times$,

~~~math
 \left|\Pr[D(2)=t\bmod p]-\frac{p(1-\rho_0)^2}{p^2-1}\right|
       \le \sqrt p\, b,\qquad
 \rho_0=\Pr[(U(2),V(2))=(0,0)\bmod p]\le b.                         \tag{1}
~~~

Thus $p\Pr[D(2)=t]=1+O(Y/\sqrt p+p^{-2})$, uniformly in all nonzero targets. For $Y\le p^{1/2-\epsilon}$ every such target is realized for all sufficiently large $p$. Pairs with identical words are included if they return. The residue zero has diagonal witnesses at every multiplier, so (1) asks only for nonzero targets. Below we treat integer determinants that are nonzero before reduction to zero.

For (1), index a zero-one matrix $A$ by the nonzero vectors of $\mathbb F_p^2$ on both sides, taking entry one when their determinant is $t$. Every row and column has sum $p$. Two independent row vectors have exactly one common neighbor because the two determinant equations are independent. Two distinct proportional rows have none. Hence $`AA^*=pI+J-\bigoplus J_{p-1}`$, where $J$ denotes the all-ones matrix and the blocks are the punctured lines. On the orthogonal complement of the constant vector this gives operator norm at most $\sqrt p$ for $A$. The nonzero part of the row law has total mass $1-\rho_0$ and squared Euclidean norm at most $b$. Separating its projection onto constants in the determinant probability gives (1).

## Prime divisors approaching the square of the label range

There is an absolute $c>0$ such that for every prime $q<c(N/Y)^2$ there are returning rows with

~~~math
                  0<|D(2)|\lt N^2,\qquad q\mid D(2).                   \tag{2}
~~~

The prime $q$ can be prescribed after $p,x$ are fixed. In particular, if $Y=p^{o(1)}$, every prime up to $p^{2-\epsilon}$ occurs for each fixed $\epsilon>0$ and all sufficiently large $p$. A single missing prime of that size forces $Y\gg p^{\epsilon/2}$. This concerns the prime divisibility of the integral determinants, including primes larger than $p$.

Consider the rational directions of all $M-1$ nonzero returning vectors of integer labels. Each has a unique primitive vector with nonnegative coordinates. Write $h$ for the largest coordinate in the primitive representative. At most $2h+1$ directions have height $h$, and each contains at most $N/h$ original nonzero vectors. If $L$ directions occur, their heights in increasing order satisfy $h_i\gg\sqrt i$. Consequently $M-1\ll N\sqrt L$ and $L\gg(N/Y)^2$, with absolute constants. A primitive integer vector remains nonzero modulo $q$. There are $q+1$ projective directions over $\mathbb F_q$. If $q+1<L$, two distinct rational directions reduce to the same one. Their representing returning rows have nonzero integer determinant divisible by $q$, proving (2) after decreasing $c$.

## Higher determinants and simultaneous lifts at the original prime

Fix an integer $s\ge2$. There exist $c_s,C_s>0$ with the following property. If $Y\le c_s\sqrt N$, every prime power $m\le c_s(N/Y)^s$ divides a nonzero integer $D(2)$ with $|D(2)|\le s!N^s$. Here $D(T)$ is the determinant of an $s$-by-$`s`$ matrix of binary words. Within each row all words have the same reading at $x$. Consequently

~~~math
 (T-x)^{s-1}\mid D(T)\text{ in }\mathbb F_p[T],\qquad
 p^{s-1}\mid D(a)\text{ for every integer }a\equiv x\pmod p.          \tag{3}
~~~

In particular, subpower support forces every prime power up to $p^{s-\epsilon}$ to occur for each fixed $s,\epsilon>0$ with integral $s\ge2$ and sufficiently large $p$. The diagonal and all rationally dependent configurations are excluded by $D(2)\ne0$. Equation (3) follows by subtracting the first column from each other column. Each entry in the resulting $s-1$ columns vanishes at $x$ and is a multiple of $p$ at every specified integer lift.

For the divisor claim, let the nonempty fibers have sizes $f_i$ and put $M_j=\sum_i f_i^j$. The $M_s\ge N^s/Y^{s-1}$ integer rows of labels furnish $L\gg_s(M_s/N)^{s/(s-1)}\gg_s(N/Y)^s$ distinct rational directions. Indeed, there are $O_s(h^{s-1})$ primitive directions of height $h$ and at most $N/h$ labels per direction. Summing the largest capacities over $L$ directions gives $M_s-1\ll_s NL^{1-1/s}$.

Each hyperplane through the origin contains at most $M_{s-1}$ directions. To count the rows in such a hyperplane, solve its nonzero linear equation for one coordinate, leaving at most $f_i^{s-1}$ choices in fiber $i$. Hölder gives $M_{s-1}\le Y^{1/s}M_s^{(s-1)/s}$. Combining this bound with the direction lower bound and $M_s\ge N^s/Y^{s-1}$ gives $L/M_{s-1}\gg_s N/Y^2$. Under the stated hypothesis each hyperplane therefore contains at most a chosen sufficiently small fraction of the directions.

Intersect the positive rays with the affine hyperplane where the sum of the coordinates is one. For $s\ge3$, Beck's theorem in affine dimension $s-1$ now gives at least $C_s L^{s-1}$ distinct spanned hyperplanes in this chart. Coning them back to the origin gives as many rational linear hyperplanes spanned by returning rows. For $s=2$, the $L$ rational directions themselves are the spanned hyperplanes. [Higher-dimensional Beck lemma, Section 2.2](https://arxiv.org/pdf/0710.3810#page=5)

Choose a primitive integer normal for every such hyperplane. At $m=\ell^a$ the reduction of a primitive normal has a unit coordinate. Up to multiplication by a unit, the number of possible reduced normals is

~~~math
       \frac{m^s-(m/\ell)^s}{m(1-1/\ell)}
       =m^{s-1}(1+\ell^{-1}+\cdots+\ell^{1-s})\le2m^{s-1}.
~~~

If $m\le c_s(N/Y)^s$ with $c_s$ sufficiently small, two different hyperplanes have equivalent normals modulo $m$. Their spanning rows together contain $s$ rationally independent rows, all annihilated modulo $m$ by the first primitive normal. Since that normal has a unit coordinate, the resulting square matrix has determinant zero modulo $m$. Its integer determinant is nonzero by independence. This proves (3) and the asserted prime-power divisibility.

For a fixed $s$, failure of this construction at even one prescribed prime power $m$ would give $Y\gg_s\min(\sqrt N,N/m^{1/s})$. None of these estimates supplies a missing prime power for every eligible multiplier. The growth bound in the unrestricted subset-sum problem remains open. [Original quantifiers for the prime-cycle problem](https://arxiv.org/pdf/1810.13363#page=3)

## Simultaneous divisibility by a prescribed integer

The prime powers can be required to divide the **same** integer determinant. For $m\ge2$ put

~~~math
 J_s(m)=m^{s-1}\prod_{\ell\mid m,\ \ell\text{ prime}}
                  (1+\ell^{-1}+\cdots+\ell^{1-s}).
~~~

Under the same small-support hypothesis $Y\le c_s\sqrt N$, every $m$ with $J_s(m)<c'_s(N/Y)^{s(s-1)}$ divides one of the nonzero determinants in (3), for an absolute constant at each fixed $s$. Indeed Chinese remaindering shows that $J_s(m)$ counts the primitive normal classes modulo $m$, up to invertible scalar multiplication. Two distinct rational hyperplanes have the same class if their number exceeds this count. The rows chosen in their union satisfy the determinant congruence at each prime power exactly dividing $m$, proving simultaneous divisibility. Primitivity gives a unit coordinate locally at each prime power. This argument does not require the same coordinate to be a unit at different primes. For $s=2$ the direction count alone works for all $Y$, with $J_2(m)<c(N/Y)^2$.

Expanding the Euler factors bounds their product by $\sum_{j\le m^{s-1}}1/j=O_s(\log(2m))$. In particular $Y=p^{o(1)}$ forces divisibility by every integer $m\le p^{s-\epsilon}$ for fixed $s\ge2$ and $0<\epsilon<s$, once $p$ is sufficiently large. The choice of matrix can depend on $m$. This strengthens the conclusion for separately chosen prime powers while keeping multiplicity $s-1$ at the original mark.
