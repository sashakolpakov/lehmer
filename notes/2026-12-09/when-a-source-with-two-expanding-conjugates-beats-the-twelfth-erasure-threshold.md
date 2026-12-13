# When a source with two expanding conjugates beats the twelfth erasure threshold

Let $t=\log\lambda$, where $\lambda>1$ solves $\lambda^{12}=\lambda^{11}+1$. Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and logarithmic Mahler measure $H\le\log2$, with at most two expanding conjugates counted with multiplicity. For every **fixed** such $\alpha$ there is an $\eta_\alpha>0$ such that, at every sufficiently large reducing prime and every reduction $y$ of $\alpha$,

$$
R_{12}(p,y)\le p^{1-(t+\eta_\alpha)/\log2}.
$$

There is a common positive margin for a family with $|H-t|\ge\delta>0$ and $d\log n=o(n)$, where $n=\lfloor\log_2p\rfloor$. The margin may be chosen in terms of $\delta$ only. If $H<t-\delta$ then actually $R_{12}=1$. This is a restriction on reductions with the specified source; it leaves the degree-unrestricted all-multiplier strict improvement open.

## The critical number is not a Mahler measure

For every **even** $k\ge6$, the positive root $\lambda_k$ of $X^k-X^{k-1}-1$ is not the Mahler measure of an algebraic integer. Reciprocating this polynomial and substituting $-X$ gives $X^k-X-1$ up to sign, irreducible by Selmer. Thus $[\mathbb Q(\lambda_k):\mathbb Q]=k$ and $N(\lambda_k)=-1$. Also $\lambda_k<\lambda_5$, the plastic number. A source of this measure would have to be a unit, since the absolute constant term of its monic minimal polynomial is at most its measure. It would have to be reciprocal by Smyth's lower bound on nonreciprocal units. Such a nontorsion reciprocal unit has norm $1$. Boyd's Theorem 1(b) shows that the Mahler measure of a norm-one algebraic integer, if of even degree, has norm $+1$. This is a contradiction. [Selmer, Theorem 1](https://www.mscand.dk/article/download/10478/8499#page=3) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Boyd, Theorem 1(b)](https://doi.org/10.1017/S0143385700003643)

In particular $H\ne t$. More quantitatively, let $r$ be the actual number of expanding conjugates and $m=[\mathbb Q(M(\alpha)):\mathbb Q]\le\binom dr$. Indeed $M(\alpha)$ is a fixed sign times the product of the expanding conjugates. Each conjugate of this product has modulus at most $M(\alpha)\le2$. If $f(X)=X^{12}-X^{11}-1$, the nonzero integer $N(f(M(\alpha)))$ then gives

$$
|f(M(\alpha))|\ge (2^{12}+2^{11}+1)^{-(m-1)} .
$$

Here $f(M(\alpha))\ne0$ because $\lambda$ is its only real root above one. Bounding the derivative of $f(e^u)$ on $[0,\log2]$ gives $|H-t|\ge e^{-C\binom dr}$ for an absolute constant $C$.

## Native counting and reduction

For any positive word length $L$ the binary native support has at most $(16L)^d e^{LH}$ elements. Use boxes of side $1/4$ on the real and imaginary parts of the archimedean embeddings, taking one complex coordinate per conjugate pair. In a common box the difference has modulus less than one at every embedding, impossible for distinct algebraic integers by the norm. At a place $\gamma$ the sums lie in modulus $\le L\max(1,|\gamma|)^{L-1}$. There are at most $16L\max(1,|\gamma|)^{L-1}$ occupied grid intervals in each real coordinate, giving the bound. If $H\le t-\delta$, the number $\ge e^{(n-12)t}$ of $12$-separated binary words on $n-12$ sites exceeds this native support for $d\log n=o(n)$. Their collision gives an exact signed tail of value one by the [separated-word construction](how-widely-separated-ones-force-a-small-nonzero-signed-tail.md).

Now suppose $H\ge t+\delta$. Put $a=(\log2/4-t)/2>0$. The sign follows for example from $(2^{1/4})^{12}-(2^{1/4})^{11}-1>0$, since $2^{11/4}<7$. If any expanding place $\gamma$ has $\log|\gamma|\ge t+a$, the ordinary native binary support has size at least $\exp((t+a)L)$. Indeed the two similarities of ratio $1/|\gamma|$ defining the binary attractor either have disjoint images, when all $2^L$ words are distinct, or have overlapping images. In the latter case iterating their union on the convex hull of the attractor gives nested compact connected sets (each successive pair of images intersects at a fixed overlap of the two images of the attractor). Their intersection is the attractor. Project onto a line joining a diametral pair: the projected interval must be covered by distinct cylinders of at most $|\gamma|^{-L}$ times its diameter. This gives $|\gamma|^L$ cylinders. Reversing the digits and scaling converts the result to the expanding reading.

Otherwise $H\le2(t+a)$, whence $rH\le4(t+a)<\log2$. Use the real $r$-dimensional contraction given by all inverse expanding conjugates, conjugate pairs interpreted as real planes. The vector with every conjugate coordinate one is cyclic by Vandermonde. Its determinant has absolute value $e^{-H}>2^{-1/r}$. The binary attractor has positive volume by Hare and Sidorov. Its distinct depth-$L$ cylinders therefore number at least $e^{LH}$, again yielding that many native values. [Hare and Sidorov, Theorem 1.1](https://arxiv.org/pdf/1506.08714#page=1)

Thus in both cases the native support is at least $\exp(L(t+\min(a,\delta)))$. Choose $L$ at most $n-12$ and $n-\lceil d\log_2(2n)\rceil-2$, as large as these allow. Then $L=n-o(n)$ and every nonzero signed native difference at length $L$ has absolute norm $\le L^d e^{LH}\le n^d2^L<p$. Hence the binary values stay distinct at every reducing prime. Shift them to the retained sites by multiplying by $y^{12}$ and take two cyclic neighbors. This gives the asserted strict exponent, for example with $\eta_\alpha=\frac12\min(a,\delta)$ in the upper-$H$ case. For bounded $d$ the positive margin is uniform even without prescribing $\delta$, by the displayed norm bound at $f(M(\alpha))$.

The argument also works with $r\le R$ and any even $k\ge6$ such that $R^2\log\lambda_k<\log2$, using $a=(\log2/R^2-\log\lambda_k)/2$.
