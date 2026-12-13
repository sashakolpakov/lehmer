# A small prime difference between positive expansions of one with a fixed reverse reading

Let $\theta$ be the plastic number, the real root of $T^3-T-1$, and put $q=1/\theta$. The following test for Lehmer uses positive binary expansions of the **fixed integer one** at $q$. It also fixes each word's reading in the reverse direction. Its witnesses belong to an explicit pair of thirteen-site blocks. Only the multiplier and the length change with the prime.

Write $P_C(T)=\sum_{i\in C}T^i$ and define
```math
 A=P_{\{4,5,7,8,9,11,12\}},\qquad B=P_{\{2,6,9,10,11,12\}}.
```
Given $N=2m+1$ and bits $b_j=b_{2m-j}$ with $b_m=0$, make an ordinary binary word
```math
 W_b(T)=T^{13N}+\sum_{j=0}^{N-1}T^{13j}
                  \big(B(T)+b_j(A(T)-B(T))\big).
 \tag{1}
```
All these words evaluate to one at $q$ and to the same algebraic integer at $\theta$, namely $\theta^{13N}+B(\theta)\sum_{j<N}\theta^{13j}$. They also have the same width-$13N+1$ reversed reading at $q$.

For $p$ prime, $n=\lfloor\log_2p\rfloor$, take either stride $a=1$ or $2$. Use $m=\lfloor((n-2)/(13a)-1)/2\rfloor$ so that every physical word $W_b(T^a)$ has degree strictly less than $n$. At unit stride the physical word reads one at $q$; at doubled stride its sequence of active digits is the same expansion, and the physical reading is one at $\sqrt q$. Define $U(p,y)$ as the minimum nonzero circle distance between two readings $W_b(y^a),W_{b'}(y^a)$ made at the **same** stride, allowing either stride; use $p$ for an empty minimum.

**Lehmer's conjecture is equivalent to** $U(p,y)\le p^{1-\epsilon}$ for some fixed $\epsilon>0$, on a density-one set of primes and at every sufficiently large such prime and every $y$ of order greater than $p^{1/3}$. This includes any nonzero residue as a possible witness, down to distance one. The two strides avoid the finitely specified polynomial roots that collapse every single-stride comparison.

## The two blocks and their symmetry

Put $Q(T)=1-T^2-T^3$ and $D=A-B$. Exact integer polynomial identities give
```math
 \begin{split}
   B+T^{13}-1 &=-Q(T)(T^{10}+T^8+T^7+T^5+T^3+1),\\
   D &=-T^2(T^2-T+1)(T^3-T-1)(T^3+T^2-1).
 \end{split}
```
Thus $A(q)=B(q)=1-q^{13}$, giving $W_b(q)=1$ by summing a geometric series. Also $D(\theta)=0$. The trimmed difference need not have width thirteen: the symmetry in the original indexing is $D(T)=T^{12}D(T^{-1})$. Consequently each difference $F(T)=W_b(T^a)-W_{b'}(T^a)$ is an integer signed word with
```math
                          F(T)=T^{a(13N-1)}F(T^{-1}).
                          \tag{2}
```
At a reciprocal nontorsion algebraic unit $\alpha$ there is an involution taking $\alpha$ to $\alpha^{-1}$. If $F(\alpha)$ is rational, (2) forces $F(\alpha)=0$. This excludes all accidental nonzero native integer targets without any estimate on the degree of $\alpha$.

Set $E(T)=(T^2-T+1)(T^3-T-1)(T^3+T^2-1)$. The integer resultant of $E(T)$ and $E(T^2)$ has absolute value $2^8 23^2$. This is verified by the Euclidean resultant algorithm; alternatively their coprimality alone suffices for sufficiently large primes. A primitive sixth root has square of order three. Each cubic root has the same nonzero absolute logarithmic Weil height as $\theta$, and its square has twice that height. Thus $E(T)$ and $E(T^2)$ cannot share a complex root. For every $p>23$ and $y\ne0$ at least one of $D(y)$ and $D(y^2)$ is nonzero.

Among binary blocks $C$ of length $d$ satisfying $C(q)=1-q^d$, length thirteen is the first at which two distinct ones agree at $\theta$. This finite statement follows by reducing words in the two cubic rings. For $d=1,\ldots,13$ the counts of blocks meeting the first condition are
```math
                      0,0,1,0,2,1,1,5,2,8,10,10,28.
```
Grouping each list by its remainder modulo $T^3-T-1$ gives zero unordered equal pairs up to length twelve and two pairs at length thirteen. No minimality of the length of other possible tests is needed here.

## Retaining ordinary growth in the prime reading

Let $a$ be a surviving stride, $x=y^{13a}$, and let $K=|S_n(y)|$ be the size of the full ordinary support. For high-order $y$, $x^2\ne1$ eventually. The prime values in (1) are a translate of the subset sums of
```math
          D(y^a)x^m(x^i+x^{-i}),\qquad 1\le i\le m .
```
Write $T_m(x)$ for the binary sums of $x^i+x^{-i}$, and $S_m(x)$ for the ordinary binary sums of $x^0,\ldots,x^{m-1}$. The identity
```math
        (x-x^{-1})x^j=(x^{j+1}+x^{-j-1})-x^{-1}(x^j+x^{-j})
```
gives $|S_m(x)|\le2|T_m(x)|^2$, since the shifted index list containing $j=0$ costs at most two translates of $T_m(x)$. Splitting the first $2m\cdot13a$ original positions into their $13a$ lanes and splitting each lane into two consecutive blocks gives $K\le 2^{O(1)}|S_m(x)|^{26a}$; the bounded remaining length is absolute. It follows that (1) at the surviving stride has at least $c K^{1/(52a)}\ge c K^{1/104}$ different prime values, for an absolute $c>0$. The converse cardinality bound by $K$ is immediate since these are ordinary physical words. Circular spacing now gives a nonzero difference of distance $\le C p/K^{1/104}$ whenever this bound is nontrivial. A fixed positive exponent in the ordinary finite-group formulation implies the claimed fixed positive exponent for $U$. [Ordinary quantifiers and their proof](https://github.com/1337isnot1337/solved-conjectures/pull/1319)

Conversely, if Lehmer fails, for any proposed $\epsilon>0$ choose a fixed nontorsion unit $\alpha$ with $\ln M(\alpha)<\epsilon\ln2$ and with measure smaller than the plastic number. Smyth's theorem makes its minimal polynomial reciprocal. By (2) no signed physical difference used in this test is a nonzero integer natively. For $X=2^n$ the full set of width-$n$ signed algebraic readings at $\alpha$ has size $O_\alpha((n+1)^d M(\alpha)^n)$, by lattice counting in the Minkowski embedding. For each permitted algebraic reading $z$ and each nonzero integer $|u|\le(2X)^{1-\epsilon}$, the nonzero norm of $z-u$ has logarithmic absolute size $O_\alpha(n)$ and hence $O_\alpha(1)$ prime divisors in $[X,2X)$. Both strides together exclude $o(X/\ln X)$ primes per dyad. Outside these exclusions the positive proportion of completely split primes retains high-order reductions of $\alpha$: primes with a reduction of order at most $(2X)^{1/3}$ divide the product of the norms of $\alpha^j-1$ for $1\le j\le(2X)^{1/3}$, of logarithmic size $O_\alpha(X^{2/3})$. Their removal costs $o(X/\ln X)$ primes. At all the remaining split primes the reductions miss the claimed interval. This contradicts the density-one requirement. [Norm sieve and order argument](when-erasing-initial-powers-makes-a-small-signed-sum-detect-lehmer.md#uniform-growth-and-the-converse-sieve) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

The existence of the single small difference at **all** required multipliers is still open. The construction fixes both algebraic readings while retaining a power of the actual ordinary support at the prime.
