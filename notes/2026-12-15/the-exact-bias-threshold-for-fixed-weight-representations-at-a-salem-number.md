# The exact bias threshold for fixed-weight representations at a Salem number

Fix a Salem number $1<\lambda<2$. Let $N_{n,k}(y)$ count the $k$-element subsets of $`\{0,\ldots,n-1\}`$ with $\sum_{i\in I}\lambda^i=y$. Define

~~~math
 U_k=\sup_{n,y}N_{n,k}(y),\qquad L_\lambda=\sup_{k\ge1}U_k^{1/k}.
~~~

**The optimal exponential base for these fixed-weight counts satisfies**

~~~math
 \frac1{\lambda-1}\ \le\ L_\lambda\ \le\ \frac1{\lambda-1}+1.          \tag{1}
~~~

Consequently the Salem gap is equivalent to a uniform bound $N_{n,k}(y)\le C^k$ over all Salem numbers in $(1,2)$, all widths, weights and endpoints. For each fixed $k$, the count is already bounded uniformly over bases, widths and endpoints. The unresolved issue is the growth of this bound with $k$.

There is an exact probability interpretation. Choose the bits independently with probability $q$ of one, and set $t=q/(1-q)$. At every width the empty word gives the unique most probable endpoint when $t<1/L_\lambda$. At equality its endpoint still maximizes the probability. At every $t>1/L_\lambda$, some finite width has an endpoint more probable than zero. Thus the critical bias $`q_*=1/(1+L_\lambda)`$ satisfies

~~~math
 \frac{\lambda-1}{2\lambda-1}\le q_*\le\frac{\lambda-1}{\lambda}.
~~~

Both endpoints of the interval are $\log\lambda+O((\log\lambda)^2)$ as $\lambda\downarrow1$. The earlier prescribed-weight estimate determines the logarithmic size of a peak for sparse sampling. The all-width threshold identifies which endpoint attains the peak, and its proof gives an estimate uniform on finite masks. [Prescribed-weight peak estimates](../../research/lehmer-mahler-measure/sampling-powers-at-a-prescribed-weight-in-the-prime-cycle.md#the-largest-fiber-for-positive-real-powers)

## A deletion identity for positive powers

Write $a=1-\lambda^{-1}$. On a finite set $J$ of exponent positions use $N_{J,k}$ for the same count. Multiplying by the target and counting each term of each representation gives, for $y>0$,

~~~math
 y N_{J,k}(y)=\sum_{j\in J:\,\lambda^j\le y}
             \lambda^j N_{J\setminus\{j\},k-1}(y-\lambda^j).          \tag{2}
~~~

The weights appearing in the sum total strictly less than $y/a$, by a finite geometric progression ending at the largest eligible power. This argument holds for every positive real base $\lambda>1$. In particular $U_1=1$ and $U_k\le U_{k-1}/a$, giving the upper bound in (1).

For a Salem number, **$`U_2=1`$**. If two powers $u,v$ have specified sum $y$, applying the embedding $\lambda\mapsto\lambda^{-1}$ also specifies $u^{-1}+v^{-1}$. Their product $uv$ and their unordered pair are then determined. No single power can be a sum of two or more powers either. Positivity would force each term to be smaller than that power, and the inverse embedding would make each term larger than the entire sum. Thus (2) gives the sharper bound $U_k\le a^{2-k}$ for every $k\ge2$.

For example, at odds $0<t<a/(1+a)$ the zero endpoint is followed by a tie among exactly the $|J|$ singleton endpoints for every nonempty $J$. Relative to the mass of the empty word, each singleton has mass exactly $t$. Every other nonzero endpoint has mass at most $\sum_{k\ge2}a^{2-k}t^k=t^2/(1-t/a)<t$. These statements use only a positive real base and its positive inverse conjugate.

For the lower bound in (1), at fixed $\lambda$ the full number of endpoints through width $n$ is at most $\exp(n\log\lambda+O_\lambda(\log(2n)))$. At each embedding $z$ of $\lambda$ the sums lie in a disk of radius $n\max(1,|z|)^{n-1}$. Use real intervals for real embeddings and squares for one member of each complex pair, all of diameter less than one. The product of these boxes contains at most one distinct algebraic integer per cell, by the nonzero integral norm of a difference. Counting cells gives the stated exponent because $\lambda$ is the sole exterior conjugate. Choose $k=\lfloor an\rfloor$ and divide $\binom nk$ by this support bound. With $h(a)=-a\log a-(1-a)\log(1-a)$, Stirling's formula gives

~~~math
 \log L_\lambda\ge\frac{h(a)-\log\lambda}{a}=-\log(\lambda-1).
~~~

More generally, for any real algebraic integer $\lambda>1$ of Mahler measure $M$, this proof gives $L_\lambda\ge1/(M-1)$ by choosing $k/n\to1-1/M$. The deletion upper bound still uses the real value $\lambda$. The additive error of one in (1) uses $M=\lambda$.

## An explicit finite width for the maximum at each weight

For each fixed Salem input and integer $k\ge1$, define

~~~math
 D_k=\left\lceil\frac{(2k-1)d\log(2k)}{\log\lambda}\right\rceil,
 \qquad W_k=k(2D_k+1),\qquad d=[\mathbb Q(\lambda):\mathbb Q].
~~~

Then $U_k=\max_y N_{W_k,k}(y)$. Thus this supremum over all widths can be computed by a finite enumeration of integer polynomial remainders at the specified input and weight.

To see this, consider a signed sum of $j\le2k$ distinct powers of $\lambda$ that vanishes and has no nonempty proper vanishing subsum. Split at any gap $g$ between consecutive exponents, with first upper exponent $u$. Write the identity as $A(\lambda)+\lambda^u B(\lambda)=0$, where $\deg A\le u-g$. Both subsums are nonzero. Each conjugate of $\lambda$ other than $\lambda$ itself has modulus at most one, so $|B(z)|\le j$ there. The integral norm gives $|B(\lambda)|\ge j^{-(d-1)}$, whereas the lower subsum gives $|B(\lambda)|\le j\lambda^{-g}$. Hence $g\le d\log j/\log\lambda$, and the diameter of the entire signed sum is at most $D_k$.

Fix one representation $A_0$ with $k$ sites in a fiber. Subtract any other $k$-site representation and cancel their common positions. Decompose the remaining signed difference into minimal vanishing subsums. Each such subsum meets $A_0$ because the powers are positive, and its entire support is within $D_k$ of a site in $A_0$. Consequently all representations are supported in the union of the integer intervals of radius $D_k$ around the $k$ reference sites. On each connected component of this union their sums agree with the corresponding sum from $A_0$, since each minimal subsum lies wholly within one component. Translate the component intervals next to one another, with the first starting at zero. Their total length is at most $W_k$. Every original representation gives a distinct $k$-site representation of the same translated target, since translating a component simply scales its common sum. This proves the claimed finite width. The same proof applies to a positive Pisot base, since its other conjugates have modulus less than one.

## The all-width probability threshold

An upper bound from (2) makes each $U_k$ a finite integer attained at some width. Concatenating a maximizing word block of weight $k$ with one of weight $\ell$ gives $U_{k+\ell}\ge U_k U_\ell$. Every representation in the first block can be joined with every representation in the second block, translated to disjoint positions. All joined words have the same endpoint. Hence $L_\lambda=\lim_{k\to\infty}U_k^{1/k}$ by superadditivity of $\log U_k$.

For a fixed width put $F_y(t)=\sum_k N_{n,k}(y)t^k$. The actual endpoint mass is $(1-q)^n F_y(t)$ and $F_0(t)=1$. Suppose $0<t<1/L_\lambda$ and some $F_y(t)>1$. Concatenate $b$ independent copies of this block, with the target in each successive block multiplied by the corresponding power of $\lambda$. At their common total endpoint the sum of word weights is at least $F_y(t)^b$. On the other hand this sum is at most $\sum_{k=0}^{bn}U_k t^k\le(1-L_\lambda t)^{-1}$, with $U_0=1$. Letting $b$ grow gives a contradiction. By continuity, $F_y(1/L_\lambda)\le1$ for each fixed width and target. Every attained $y>0$ has $F_y$ strictly increasing, hence $F_y(t)<1$ below the threshold. Above it, some $U_k t^k>1$, which supplies a finite witness. Adding further sites retains its representations and leaves $F_0=1$, so the failure persists at every larger width. The same threshold applies if arbitrary finite masks are permitted, by filling all skipped sites with zeros in the full word.

## Every fixed number of terms is uniformly controlled

For any positive real algebraic $\lambda>1$, every $y>0$ and every fixed $j\ge1$, there is a finite bound $N_{J,j}(y)\le C_j$ independent of the base, mask and target. In the nondegenerate unit equation $\sum_{i=1}^j (1/y)z_i=1$, take the $z_i$ from the powers of $\lambda$. Their tuples belong to a multiplicative group of rank at most $j$, and positivity excludes vanishing subsums. The uniform bound for such equations applies to the ordered solutions, thus also to the unordered ones. [Evertse, Schlickewei and Schmidt](https://arxiv.org/abs/math/0409604)

This also gives a uniform error for truncating the polynomial of **each individual endpoint** at any prescribed weight $r$. If $0<t\le c a$ with fixed $c<1$, induction from $U_{r+1}\le C_{r+1}$ in (2) yields

~~~math
 0\le F_y(t)-\sum_{k=0}^r N_{J,k}(y)t^k
 \le \frac{C_{r+1}t^{r+1}}{1-c}.
~~~

Here $F_y$ is taken on the same mask $J$. When two count sequences first differ at a fixed index $r$, their integer coefficients there differ by at least one. Thus for sufficiently small $t$ subject to this bound, the first differing coefficient determines their probability ordering uniformly in the width. The constants from the fixed-dimensional unit equation do not give the $C^k$ needed in (1).

Indeed, if Salem numbers approach one, then for **each** prescribed $r$ there are Salem bases with $U_1=\cdots=U_r=1$ and arbitrarily large $L_\lambda$. To see this, take the fixed exponent $K=K(2r,1)$ in the bounded-arity relation-removal theorem. No two distinct conjugates of a Salem number $\lambda_0$ have torsion quotient: sending one to the unique exterior conjugate rules this out. Thus the power-stable representative in that theorem is $\lambda_0$ itself, and $\lambda=\lambda_0^K$ is again Salem, with no signed return of arity at most $2r$. Two different representations at any weight $k\le r$ would supply just such a return. Since $K$ is fixed, $\lambda_0^K$ still approaches one, and (1) forces $L_\lambda$ to diverge. This identifies the required control on the tail of the weights even when each prescribed initial maximum has been computed exactly. [Fixed-power removal of bounded-arity relations](../2026-12-11/one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md)

## Exact transfer to finite prime cycles

Let $P$ be the minimal polynomial of a fixed Salem number $1<\lambda<2$, of degree $d$. For a prime $p$ and any scalar root $x$ of $P$ in $\mathbb F_p$, compare all binary words through width $m$ at $x$ and $\lambda$. Their partitions by endpoint agree, simultaneously at every width up to $m$, whenever

~~~math
                 m^d\lambda^{m-1}\lt p.                                    \tag{3}
~~~

Indeed, a nonzero native difference $W(\lambda)$ has nonzero integral norm of absolute value at most the left side, by multiplying $|W(z)|\le m\max(1,|z|)^{m-1}$ over the roots. If $W(x)=0$, the resultant $`\mathop{\mathrm{Res}}(P,W)`$ is divisible by $p$, contradicting that bound. Native equalities reduce at every scalar root. Thus all fixed-weight counts, the empty endpoint and every biased probability transfer exactly to the matched residues. [Comparison with the first extra modular collision](the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md)

In particular, a single finite prime cycle computes **all** the all-width maxima $U_1,\ldots,U_K$ for any prescribed $K$. Take $m=W_K$ and any prime above the bound in (3) with a scalar root of $P$. Such primes exist by complete splitting. The widths $W_k$ increase with $k$, so taking the maximum in each of the first $K$ layers of this one finite word returns the exact native maximum on that layer.

In particular, put $n(p)=\lceil\log_2p\rceil$. For this fixed $P$, (3) holds at $m=n(p)$ for **every sufficiently large prime** having a scalar root, since $\log\lambda<\log2$. There are infinitely many such primes, for instance the primes splitting completely in the splitting field. Denote the finite-cycle counts by $N^{(p,x)}_{n,k}(z)$. Then

~~~math
 L_\lambda=
 \lim_{\substack{p\to\infty\\ x\in\mathbb F_p,\ P(x)=0}}
 \max_{1\le k\le n(p),\ z\in\mathbb F_p}
       \big(N^{(p,x)}_{n(p),k}(z)\big)^{1/k}.
~~~

The upper bound holds by (3). For the lower bound, every finite native witness fits eventually in the growing window, with zeros on the unused sites. Both arguments hold for every scalar root at each such prime. Likewise, for each fixed $t<1/L_\lambda$ zero is uniquely most probable throughout these windows, and for each fixed $t>1/L_\lambda$ a nonzero residue is more probable than zero at their full width for all sufficiently large such primes. At equality zero remains a maximizer. These quantifiers fix the Salem source before taking primes to infinity.

As a finite check, take $P=T^4-T^3-T^2-T+1$, $p=1000000223$, $x=676372473$ and width $14$. Here $P(x)=0$ modulo $p$ and $14^4 2^{13}=314703872<p$. Direct enumeration of the $16384$ words gives $10200$ distinct endpoints, with maximum fixed-weight multiplicities, in order from $k=0$ through $14$,

~~~text
 1, 1, 1, 1, 2, 3, 3, 3, 3, 3, 2, 1, 1, 1, 1.
~~~

Computing the integer coefficient vectors modulo $P$ and the residues modulo $p$ gives the same labeled partition and all the same fixed-weight counts. [The quartic Salem polynomial and its two real conjugates](the-exact-five-radii-of-the-salem-gram-generating-function.md#an-exact-quartic-check-from-the-coefficient-vectors)
