# The joint support of several scalar shifts

## How the information in different shifts adds

Let $\alpha$ be a nontorsion algebraic unit, $P$ its minimal polynomial, $d=\deg P$ and $H=\ln M(P)$. Use one common binary word $`f=(f_0,\ldots,f_{n-1})`$ in all readings. Fix an integer $1\le j\le n$ with $jH\le1/50$.

Choose distinct rationals $`a_i/b_i`$ in lowest terms, $`b_i>0`$. At the $`i`$th shift take the $`l_i`$ readings

~~~math
        \sum_{v=0}^{n-1} f_v(a_i+b_i v)^{j-1-r}\alpha^v,
                  \qquad 0\le r\lt l_i.
~~~

Use $0^0=1$, put $`L=\sum_i l_i`$, assume $1\le L\le j$ and write

~~~math
                 Q=\prod_i \max(|a_i|,b_i)^{l_i}.
~~~

**Theorem.** The logarithm of the number of distinct joint values is

~~~math
         \boxed{\displaystyle
            L nH+(j-L)\min(nH,d\ln Q)+O(dj^2\ln(2n)).}                \tag{1}
~~~

The implied constant is absolute, independent of the numerators and denominators. For a single positive integer shift $A$ with just the highest power this is $nH+(j-1)\min(nH,d\ln A)$ up to the same error. For $L$ distinct positive integer shifts with one power each, the threshold depends on their **product**. A single shift with $L$ consecutive powers instead uses $Q=A^L$.

The proof gives a formula for every rational linear map on the coefficients of the polynomial in the shift. The upper estimates continue to hold after reduction at any prime where the readings are defined. The final section proves a simultaneous two-sided version in one prime cycle across the whole range of shifts, conditional on failure of uniform growth.

## An integer matrix on the coefficients

Put $\mathcal O=\mathbb Z[\alpha]$. Let $Y$ be the vector of the $j$ coefficients in increasing order of

~~~math
                G_f(Z)=\sum_{v=0}^{n-1} f_v(Z+v)^{j-1}\alpha^v .
~~~

Let $M$ be any integer matrix of $j$ columns and rational rank $L$. The integer kernel $K=\ker M\cap\mathbb Z^j$ has rank $r=j-L$. Write $`\lambda_1\le\cdots\le\lambda_r`$ for its successive Euclidean minima, so $`\lambda_i`$ is the least radius containing $i$ independent lattice vectors. We claim

~~~math
    \boxed{\displaystyle
       \ln|\{M Y(f): f\in\{0,1\}^n\}|
         =L nH+\sum_{i=1}^{r}\min(nH,d\ln\lambda_i)
                                    +O(d j^2\ln(2n)).}               \tag{2}
~~~

The cases $L=0,j$ are allowed. A rational matrix can first be cleared of denominators. The upper bound also holds for the image of the stated integer matrix after reducing $\alpha$ to a root of $P$ modulo a prime.

At each embedding $\sigma$ into $\mathbb C$ put

~~~math
         B_\sigma=(2n)^j\max(1,|\sigma\alpha|)^n,\qquad
         V=\prod_\sigma B_\sigma=\exp(nH+dj\ln(2n)).
~~~

Each coordinate of $Y$, even on ternary differences, has absolute value at most $`B_\sigma`$ there. For any positive radii $`R_\sigma`$ equal on conjugate pairs, the number of elements of $\mathcal O$ satisfying all the bounds $`|\sigma y|\le R_\sigma`$ is at most

~~~math
                     8^d\max(1,\prod_\sigma R_\sigma).              \tag{3}
~~~

Indeed put $`B=(\prod R_\sigma)^{1/d}`$ and rescale each embedding by $`B/R_\sigma`$. The product of the absolute values of the rescaled differences of distinct points remains at least one. Use intervals of length $1/2$ for the real coordinates and for the real and imaginary parts at one representative of each complex pair.

Two words have the same $Y$ exactly when their polynomial difference is divisible by $P^j$. In fact the coordinates are the values of $`(T\,d/dT)^a f`$ at $\alpha$ for $`0\le a<j`$ times nonzero binomial coefficients, in reverse order. The Euler derivatives and ordinary derivatives are related by an invertible triangular transformation since $\alpha\ne0$. The [volume bound (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) therefore gives

~~~math
                          \ln|\{Y(f)\}|\ge jnH .                     \tag{4}
~~~

## Packing the image and the fibers

Choose independent $`v_i\in K`$ successively, each a shortest vector outside the preceding real span, so $`\|v_i\|=\lambda_i`$. If $r>0$, the lattice they generate has index at most $r^{r/2}$ in $K$. Indeed in their orthonormalized coordinates an open box of side lengths $`\lambda_i/\sqrt r`$ has disjoint translates by $K$. A nonzero difference lying in $K$ whose last nonzero coordinate is $i$ would have length strictly below $`\lambda_i`$. Hence

~~~math
            r^{-r/2}\prod_i\lambda_i\le\det K
                \le\det(\mathbb Z v_1+\cdots+\mathbb Z v_r)
                \le\prod_i\lambda_i .                              \tag{5}
~~~

For the lower bound in (2) consider one fiber of $M$ on the set in (4). Differences of its elements are in $`K\otimes_{\mathbb Z}\mathcal O`$, by expanding each coordinate in the integral power basis of the order $\mathcal O$. By (5) we can partition the fiber into at most $r^{rd/2}$ pieces such that differences inside a piece are $`\sum_i z_i v_i`$ with $`z_i\in\mathcal O`$. Fix a reference element of that piece. Each coefficient satisfies

~~~math
                   |\sigma z_i|\le
                       2\sqrt j\, r^{r/2} B_\sigma/\lambda_i .
~~~

Indeed the dual coordinate functional on the real span has norm at most the product of the other lengths divided by the covolume of the generated lattice, and the same bound holds on the complexification. Apply (3) to each coefficient. The log size of the fiber is at most

~~~math
             \sum_i (nH-d\ln\lambda_i)_++O(dj^2\ln(2n)).
~~~

For $r=0$ each fiber is a singleton. Subtracting from (4) gives the required lower bound.

For the upper bound project off the span of the first $q$ vectors, taking all indices with $`d\ln\lambda_i\le nH`$. Let $`K_0`$ be the integer saturation of these $q$ vectors. The orthogonal projection $\pi$ has image lattice $\pi\mathbb Z^j$ of rank $j-q$ and covolume $`1/\det K_0`$. Indeed a basis of the saturated lattice extends to an integer basis, and orthogonal projection factors its volume. The reading $M Y$ is determined by $\pi Y$.

Choose $j-q$ projected coordinate vectors forming a basis of maximum volume among such choices. Their volume is at most one, so their lattice has index at most $`\det K_0\le\prod_{i\le q}\lambda_i`$ in the image lattice. In this basis each projected coordinate vector has entries of absolute value at most one by column replacement. Partition the projected words into at most $`(\det K_0)^d`$ pieces according to the cosets of the chosen lattice in each of the $d$ power-basis components. Within a piece, differences from a reference word have basis coordinates in $\mathcal O$, bounded by $`2jB_\sigma`$ in each embedding. Equation (3) bounds the log of the total count by

~~~math
               d\sum_{i\le q}\ln\lambda_i+(j-q)nH
                            +O(dj^2\ln(2n)).
~~~

This is (2), including projection onto the zero space. The upper bound used no lower estimate on the full support, so it holds without the restriction on $jH$.

## Applying the matrix formula to the shifts

At $`a_i/b_i`$ use the coefficient of $Z^r$ in $`G_f(a_i/b_i+Z)`$, multiplied by $`b_i^{j-1-r}`$. This gives the stated reading times $\binom{j-1}r$, and is an integer matrix on the coefficients of $`G_f`$. Its integer kernel consists of the polynomials of degree below $j$ divisible over $\mathbb Z$ by

~~~math
                           C(Z)=\prod_i (b_i Z-a_i)^{l_i}
~~~

by multiplicity and Gauss's lemma. This kernel has rank $j-L$. Every nonzero element has coefficient norm at least its Mahler measure by Jensen and Parseval, hence at least $M(C)=Q$. The $j-L$ fitting shifts of $C$ have norm at most $2^L Q$ by the coefficient one-norm. Thus $`Q\le\lambda_i\le 2^L Q`$ for every minimum, proving (1). At primes $p>j$ all the displayed binomial factors are invertible.

## A simultaneous transition in a single prime cycle

Use $n=N^3$ and the short ordinary log count $s$ at length $N$ in the [scalar experiment](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#two-sets-in-the-same-prime-cycle). In the joint readings replace $\alpha$ by the same $x$ in $`\mathbb F_p`$ throughout, and denote the joint log count by $W$. Suppose uniform exponential growth fails. Fix $K\ge1$ and any sequence $`u_N\to\infty`$ with $`u_N\le\sqrt N`$. Then at a positive proportion of $n$-bit primes for each sufficiently large $N$ there is a single $x$ with $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$ such that

~~~math
       \boxed{\displaystyle
            \frac{N W}{ns}= L+(j-L)\min\left(1,
                        \frac{\ln Q}{N^2 u_N}\right)+o(1).}            \tag{6}
~~~

This holds simultaneously for every $1\le j\le K$, every choice of multiplicities with $L\le j$, and all distinct rational shifts in lowest terms with $`\max(|a_i|,b_i)\le 2^{n/4}`$. The integer shifts can range up to $2^{n/2}$ in absolute value. In particular the errors are uniform across both sides of the transition.

For the proof fix a nontorsion unit $\alpha$ with irreducible polynomial $P$, degree $d$ and $`0<H<1/(100K)`$ as in the [scalar construction](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#preserving-all-orders-in-one-scalar-sum). Use [the degree enlargement](the-shift-size-needed-to-approach-the-abel-bound.md#increasing-the-degree-without-changing-the-measure), now taking eight distinct primes $b$ with

~~~math
                            b\sim HN/(d u_N).
~~~

They exist by the prime number theorem, since the target tends to infinity. Each polynomial $P(T^b)$ is irreducible for large $N$ by the norm argument there and has degree $D=bd$ and log measure $H$. The product of the eight primes is $`\gg_{P} N^4`$. Excluding the integers one modulo their product costs $o(2^n/n)$. At a positive proportion of the primes there is a root $y$ of $P$ in the required order interval. Select one of the eight $b$ coprime to $p-1$, and take $x^b=y$, which preserves the order.

At a complex root of $P(T^b)$ the short binary log support is at least $NH$ by (4) with $j=1$. It transfers exactly since each nonzero short difference has log norm at most $NH+D\ln N=o(n)$. Splitting into $b$ classes of exponents modulo $b$ gives $`s\le NH+O_P(b\ln(2N/b))=NH+o(N)`$ as in the degree enlargement proof.

For the long readings the number of vectors $Y$ on all ternary differences at each $j\le K$ is at most $`\exp(jnH+O_K(D\ln(2n)))`$ by (3). There are $`O_K(2^{n/2})`$ individual scalar rows of the specified types, including the rational shifts. Each nonzero row value on a difference has log absolute norm $`O_{P,K}(Dn)`$ and thus excludes $`O_{P,K}(D)`$ primes of $n$ bits. Taking the union over rows, vectors, orders and all eight choices of $b$ excludes at most

~~~math
                \exp\big(n(KH+(\ln2)/2)+o(n)\big)=o(2^n/n)
~~~

primes. On the remaining primes every individual partition transfers exactly, hence so do **all** the joint partitions. Applying (1) with degree $D$ and using $`D/(nH)\sim1/(N^2u_N)`$ gives (6), since the minimum with one makes this relative approximation uniform. The calculation permits simultaneous saturation of all the large-shift readings under failure. It gives no uniform positive lower bound on $s/N$.
