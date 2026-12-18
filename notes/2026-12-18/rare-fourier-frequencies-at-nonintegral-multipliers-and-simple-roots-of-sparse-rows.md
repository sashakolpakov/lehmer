# Rare Fourier frequencies at simple roots of integer polynomials

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$ and $n=\lceil\log_2 p\rceil$. For $h\in\mathbb F_p$ let $v_i(h)\in(-1/2,1/2)$ represent $hx^i/p$ modulo one. Write

~~~math
 U(h)=\prod_{i=0}^{n-1}|\cos(\pi v_i(h))|,\qquad
 N(L)=\#\{h:-\ln U(h)\le L\}.
~~~

At a fixed primitive irreducible integer polynomial of Mahler measure at least two, $N(L)$ is polynomial in $n$ for each fixed $L$. This includes nonmonic sources and the critical measure two. A quantitative version also bounds the ordinary subset sums at moving simple roots. The estimate uses the complete product over places of the marked irreducible factor.

## Counting the frequencies that share an integer recurrence

Let $W\in\mathbb Z[T]$ have degree $1\le D<n$, coefficient length $B=\sum_i|W_i|$, and satisfy $W(x)=0$, $W'(x)\ne0$ in $\mathbb F_p$. There is exactly one primitive irreducible factor $P$ of $W$ up to sign whose reduction vanishes at $x$. Set $d=\deg P$, $M=M(P)$, $a=n-D+1$, and

~~~math
 V=DB\big(p/M^a\big)^{1/d},\qquad
 h_{\mathbb Z}(s)=\inf_{t>0}
       \left(ts+\ln\sum_{j\in\mathbb Z} e^{-t j^2}\right).
~~~

For every $L\ge0$,

~~~math
 N(L)\le
 \exp\!\left(nh_{\mathbb Z}\!\left(\frac{2B^2L}{\pi^2 n}\right)\right)
 (1+2V)^d.                                                     \tag{1}
~~~

If $V<1$, the last factor in (1) can be replaced by one. The condition $W'(x)\ne0$ is local to the selected root. Other roots modulo $p$ can be multiple, and $p$ may divide the leading coefficient of $W$.

**Integer errors.** With $S$ the forward shift, let $b_i(h)=(W(S)v(h))_i$ for $0\le i<n-D$. These numbers are integers by $W(x)=0$. By the $\ell^2$ triangle inequality applied to the shifted vectors and $-\ln|\cos(\pi t)|\ge\pi^2 t^2/2$ on the centered interval,

~~~math
 \sum_i b_i(h)^2\le B^2\sum_j v_j(h)^2\le 2B^2L/\pi^2
~~~

for each frequency counted. Bounding the number of possible integer vectors by the discrete Gaussian sum in at most $n$ coordinates and optimizing $t$ yields the exponential factor of (1).

**Separating two frequencies.** Let $h\ne h'$ give the same error list. The integers $u_i=p(v_i(h)-v_i(h'))$ satisfy $|u_i|<p$, $u_i\equiv(h-h')x^i\bmod p$ and $(W(S)u)_i=0$ on the observed interval. With $z$ a root of $P$ and $Q_z(T)=W(T)/(T-z)$, put $w=(Q_z(S)u)_0\in\mathbb Q(z)$. The recurrence gives

~~~math
 (Q_z(S)u)_j=z^j w,\qquad 0\le j\le n-D .
~~~

At each embedding in a nonarchimedean algebraic closure above a prime $\ell$, let $R=\max(1,|z|_\ell)$, with $|\ell|_\ell=\ell^{-1}$. Multiplicativity of the Gauss norm gives $`\|Q_z\|_{\rm Gauss}\le R^{-1}`$. At each complex embedding one has $\max_i |[T^i]Q_z|\le B/R$ for $R=\max(1,|z|)$. Indeed the upper-coefficient formula involves powers $z^j$, $j\ge0$, when $|z|\le1$. The lower-coefficient formula involves powers $z^{-j}$, $j\ge1$, when $|z|>1$. Applying these bounds at $j=0,n-D$ gives

~~~math
 |w|_\ell\le R^{-a},\qquad |w|_\infty\le DBp R^{-a}.
~~~

At $p$, Hensel's lemma gives exactly one root $z_0$ of $W$ congruent to $x$. It belongs to $\mathbb Z_p$ and is a root of $P$. To see uniqueness over $\overline{\mathbb Q}_p$, divide $W$ by $T-z_0$ in $\mathbb Z_p[T]$ and observe that the quotient takes the nonzero residue $W'(x)$ on the entire residue class. At the corresponding embedding,

~~~math
 w\equiv(h-h')W'(x)\not\equiv0\pmod p .
~~~

At each of the other $d-1$ embeddings above $p$, an integer representative $\tilde x$ satisfies $|\tilde x-z|_p=R$. Hence $|Q_z(\tilde x)|_p\le p^{-1}R^{-1}$. For each shift $j$, the integer coefficients of the vector $u_{i+j}-(\tilde h-\tilde h')\tilde x^{i+j}$ are multiples of $p$, where tildes denote integer representatives. The Gauss norm bound and the bound on $Q_z(\tilde x)$ therefore improve the estimate for $|(Q_z(S)u)_j|_p$ to $p^{-1}R^{-1}$. Combining the two endpoint shifts again gives $|w|_p\le p^{-1}R^{-a}$.

Take products over the embeddings, counting conjugate complex embeddings separately. The product over all finite embeddings of $\max(1,|z|_\ell)$ is $`|\mathop{\mathrm{lc}}(P)|`$, by primitivity and the Gauss norm formula. The product formula for $w\ne0$ now gives

~~~math
 \prod_{\sigma:\mathbb Q(z)\hookrightarrow\mathbb C}
 \frac{|\sigma w|\max(1,|\sigma z|)^a}{p}
 \ \ge\ \frac{M^a}{p}.                                     \tag{2}
~~~

To count a single error class, fix a reference frequency in it and apply the same linear map to its differences from the others. In the real embedding space (one complex coordinate for each conjugate pair), scale coordinate $\sigma$ by $\max(1,|\sigma z|)^a/p$. The images have pairwise maximum distance at most $DB$, by the archimedean estimate. By (2) the pairwise distance is at least $\delta=(M^a/p)^{1/d}$. Disjoint open balls of radius $\delta/2$ therefore fit inside a ball of radius $DB+\delta/2$ for the maximum norm, whose ball volume scales with real dimension $d$. Their number is at most $(1+2V)^d$, and if $V<1$ two different images are impossible. This proves (1).

## Fixed sources and positive growth at moving roots

For fixed primitive irreducible $W=P$ with $M(P)\ge2$, the factor $V$ is bounded independently of $p$ at all simple reducing roots. If $M(P)>2$, then $V\to0$. In that case, for every sufficiently large reducing prime, the entire list of integer errors determines the frequency at every loss. For $1\le L\le n$ we have

~~~math
 \ln N(L)\ll_P 1+L\ln(en/L).                                \tag{3}
~~~

Indeed $h_{\mathbb Z}(s)=O(s\ln(e/s))$ as $s\downarrow0$, by taking $t=\ln(1/s)$ in the theta sum. Bounded positive $s$ cause only a fixed constant. A fixed polynomial is separable in characteristic zero, so all its roots modulo $p$ are simple for all sufficiently large reducing primes. The regime $1<M(P)<2$ admits more precise fixed-source counts for algebraic units. [Rare frequencies at fixed units](how-many-rare-binary-fourier-frequencies-fit-a-fixed-total-loss.md)

For moving $W$, assume there are fixed constants $\epsilon>0$, $M_0>1$, $B_0$ with $D\le(1-\epsilon)n$, $M(P)\ge M_0$, $B\le B_0$ and $d\ln(2D)=o(n)$. At every such simple root,

~~~math
 \frac1n\ln\frac{p}{N(\lambda n)}
 \ge \min(\ln2,\epsilon\ln M_0)
       -h_{\mathbb Z}(2B_0^2\lambda/\pi^2)-o(1).             \tag{4}
~~~

In fact $d\ln(1+2V)\le d\ln(1+2DB)+(\ln p-a\ln M)_+$. Let $Y_n$ be the number of distinct ordinary subset sums of the first $n$ powers. Parseval for the fair binary word, followed by Cauchy–Schwarz on its support, gives

~~~math
 Y_n^{-1}\le p^{-1}\sum_h U(h)^2
          \le N(\lambda n)/p+e^{-2\lambda n}.
~~~

Choose $\lambda>0$ so that the theta term in (4) is less than half the positive minimum. This proves exponential growth for the original word with a positive exponent depending only on $\epsilon,M_0,B_0$. The hypothesis on $M_0$ already holds with $M_0=2$ when $P$ has leading or constant coefficient of absolute value at least two.

## An explicit exponent from independent copies of a short block

Write $`A=\max(|P(0)|,|\mathop{\mathrm{lc}}(P)|)`$. Suppose $P$ is primitive irreducible, $P(x)=0\bmod p$, $k$ is a positive integer strictly less than $A$, and $m=\lceil n/k\rceil$ satisfies

~~~math
 (m-1)\ln M(P)+d\ln(km)<\ln p .                             \tag{5}
~~~

Then, with $b_k=4^{-k}\binom{2k}{k}$,

~~~math
             Y_n\ge b_k^{-n/k}.                             \tag{6}
~~~

This argument only requires $P(x)=0$. Partition the $n$ sites into $k$ consecutive blocks of lengths at most $m$. The $2k$-th Fourier moment of each block of length $r$ is $b_k^r$. Indeed it counts equality modulo $p$ of the sums of two lists of $k$ fair words. Their digitwise difference polynomial $F$ has degree at most $m-1$ and coefficients of absolute value at most $k$. A nonzero $F$ cannot be divisible by $P$ over $\mathbb Q$, since after removing powers of $T$ its leading and constant coefficients are both nonzero and bounded by $k<A$ (use Gauss's lemma and $P(0)\ne0$). Hence its nonzero integer resultant with $P$ has absolute value at most $M(P)^{m-1}(km)^d<p$. A common root modulo $p$ is impossible. Sitewise equality independently has probability $b_k$ at every site. Shifting the block multiplies its argument by a nonzero scalar. Hölder applied to the product of the squared block amplitudes gives the full collision probability at most $b_k^{n/k}$, proving (6).

For example, at roots of any primitive irreducible binomial of height three, with degree $d=o(n/\ln n)$, (5) holds for $k=2$ since $M(P)=3$. Thus $Y_n\ge(8/3)^{n/2}\ge p^{\ln(8/3)/(2\ln2)}$ at every such prime. The exponent is approximately $0.7075$.

The same explicit bound holds at every sufficiently large prime for all roots of the rational trace equation

~~~math
 x^j+x^{-j}=s/3,\qquad |s|<6,\quad 3\nmid s,\quad
 1\le j\le\gamma n/\ln n,\qquad
 \gamma<\tfrac12\ln(4/3).                                   \tag{7}
~~~

Here $s$ is an integer and $\gamma>0$ is fixed. To see this, write $P=3T^{2j}-sT^j+3$. Its roots have modulus one and none is a root of unity, since a root of unity would make the rational $s/3$ an algebraic integer. The polynomial is primitive, and a factorization into primitive irreducibles could have only one nonmonic factor counted with multiplicity, since its leading coefficient is prime. A monic factor with all roots of modulus one would be cyclotomic by Kronecker's theorem. Thus $P$ is irreducible, has degree $2j$ and has $M(P)=A=3$.

In the proof of (6) with $k=2$, sharpen (5) by applying Parseval to each of the two sets $z^j=\lambda$, where $\lambda+\lambda^{-1}=s/3$. With $F(T)=\sum_{i<m}c_iT^i$, $|c_i|\le2$, discrete orthogonality followed by Cauchy–Schwarz gives

~~~math
 \frac1j\sum_{z^j=\lambda}|F(z)|^2
 =\sum_{r\lt j}\left|\sum_{\ell\ge0}c_{r+\ell j}\lambda^\ell\right|^2
 \le 4m\lceil m/j\rceil ,
~~~

where the sums start at zero and out-of-word coefficients vanish. The arithmetic-geometric mean inequality on each of the two sets yields

~~~math
 |\mathop{\mathrm{Res}}(P,F)|\le
 3^{m-1}\big(4m\lceil m/j\rceil\big)^j.
~~~

Uniformly over (7), the logarithm of the last factor is at most $(\gamma+o(1))n$. Indeed $j\ln(4m(1+m/j))$ increases with $j$, and at $j=\gamma n/\ln n$ it is $(\gamma+o(1))n$. Since $m=\lceil n/2\rceil$, the log resultant is at most $(\tfrac12\ln3+\gamma+o(1))n<\ln p$. Consequently the same moment identity and (6) hold over the entire range (7).
