# From a direct sum to full coverage in bounded time

Write $n=\lceil\log_2p\rceil$ for an odd prime $p$. Let $S_m(x)$ be the set of subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$, including the empty sum. Put $`S_0(x)=\{0\}`$. Fix an integer $k\ge278$ and a primitive root $g$ modulo $p$. Adding $k$ positions at a time gives

~~~math
         S_{km}(g)=\sum_{j=0}^{k-1}g^j S_m(g^k).
~~~

Call this sum direct if two representations of the same element agree in each of the $k$ summands as field elements. Different subsets giving the same element within a single summand are allowed. Define

~~~math
 \begin{aligned}
 D &=\max\{m:|S_{km}(g)|=|S_m(g^k)|^k\},
 \\ F &=\min\{m:|S_{km}(g)|=p\}.
 \end{aligned}
~~~

Directness persists at shorter lengths. Coverage persists at longer ones and eventually holds, for example by using repeated occurrences of $1$. Since a prime is never a perfect $`k`$th power, $D<F$.

## A test using just the first covering time

The growth assertion is that $\ln|S_n(x)|\ge\delta n$ for some absolute $\delta>0$, all sufficiently large primes $p$ and every multiplier of order at least $n$.

**Theorem.** Fix any $1\le a<b$ and any positive integer function $u(n)\to\infty$ with $u(n)=o(n)$. Growth is equivalent to the following assertion for **one** integer $k\ge278$. At arbitrarily large bit lengths $n$, for all but a vanishing fraction of the primes of that length, every primitive root with $an\le F\le bn$ satisfies

~~~math
                 \boxed{\displaystyle
                 |S_{km}(g)|<|S_m(g^k)|^k,\qquad m=F-u(n).}             \tag{1}
~~~

One can require $k$ to be a power of two. One may also replace $F$ by the first $m$ for which $|S_m(g^k)|^k>p$. This second time can be read from $g^k$ alone.

**Stronger converse.** If growth fails, for every such $k,a,b$ there are constants $c>0$ and $C<\infty$ such that at **every** sufficiently large bit length at least a fraction $c$ of its primes admit a primitive root with

~~~math
              an\lt D\lt F\lt bn,\qquad F-D\le C,
              \qquad |S_{kD}(g)|=|S_D(g^k)|^k\ge c p .               \tag{2}
~~~

In fact at time $D+C$ every residue can be obtained even when in each class $j\bmod k$ the number of chosen positions is prescribed independently within $c(D+C)$ of $(D+C)/2$. We can demand that the primes split completely in any fixed number field, changing the constants.

The positive fraction in the support bound follows from $F-D\le C$, since each new position can at most double the support. The issue left open in (1) is to force **one** relation that fails to vanish separately in the classes before coverage.

## Proof of the test

Under growth, take $k\delta>2\ln 2$. For $h=\lceil n/2\rceil$, the two blocks of length at most $h$ give $|S_h(g^k)|^2\ge |S_n(g^k)|\ge e^{\delta n}$ since $(p-1)/\gcd(k,p-1)\ge n$ eventually. Thus $D<h$ and both versions of (1) follow whenever the indicated time is at least $an$.

For the converse let $`Q=\min\{m:|S_m(g^k)|^k>p\}`$. Then $D<Q\le F$ by directness and the nonexistence of an integral $`k`$th root of $p$. Hence (2) contradicts either version of (1) once $u(n)>C$. It remains to prove (2).

## Choosing a fixed set of algebraic inputs

Choose a nonempty open interval for $H$ strictly inside

~~~math
           \left(\frac{\ln 2}{bk},\frac{\ln 2}{ak}\right).
~~~

Its upper endpoint is below $1/400$. Under failure of growth the [choice of a unit](primitive-root-readings-from-independent-units.md#choosing-the-size-of-the-support) gives a fixed nontorsion unit $\alpha$ with $H=\ln M(\alpha)$ in that interval, at least $1000^2+1$ multiplicatively independent conjugates, and minimal polynomial $P$ such that $P(T^i)$ is irreducible for every $i\ge1$.

Use [simultaneous reductions of bounded index](primitive-root-readings-from-independent-units.md#simultaneous-reductions-of-bounded-index) and the [primitive lift](primitive-root-readings-from-independent-units.md#lifting-to-primitive-roots-without-losing-the-order) there with $j=1$. The counting input is the [prime ideal estimate](prime-ideal-counts-at-exponential-degrees.md), using [Cureton and Thorner, Theorem 1.1, version 2](https://hexagonmath.org/pdf/2610.00200v2#page=3). For a fixed positive fraction of the primes at each sufficiently large bit length there are a primitive root $g$ and an integer $I$ with $k\mid I\mid T$ for a fixed $T$, such that $P(g^I)=0\bmod p$. The splitting restriction is permitted in that argument.

Take $\gamma$ a root of $P(T^I)$ and set $\beta=\gamma^k$. We have a reduction $\mathbb Z[\gamma]\to\mathbb F_p$ sending $\gamma$ to $g$. Irreducibility gives

~~~math
   [\mathbb Q(\gamma):\mathbb Q(\beta)]=k,\qquad
   \ln M(\gamma)=\ln M(\beta)=H,\qquad
   O=\mathbb Z[\gamma]=\bigoplus_{j=0}^{k-1}\gamma^j\mathbb Z[\beta] .
~~~

The measure identities follow by taking all roots of each substituted factor. All subsequent constants can be taken uniformly over this finite list of $\gamma$.

## An interval of bounded length

Write $d=[\mathbb Q(\gamma):\mathbb Q]$ and $s$ for the number of conjugates of $\gamma$ of modulus one, counting both members of a complex pair. For each embedding $\sigma$ put

~~~math
 R_\sigma(m)=
 \begin{cases}
  |\sigma\gamma|^{km},&|\sigma\gamma|>1,
  \\ m,&|\sigma\gamma|=1,
  \\ 1,&|\sigma\gamma|<1 .
 \end{cases}
 \qquad
 W(m)=\prod_\sigma R_\sigma(m)=e^{kmH}m^s .
~~~

For any difference $z$ of two exact binary sums of length $km$, geometric summation gives $|\sigma z|\ll_\gamma R_\sigma(m)$. A nonzero difference killed by reduction has absolute norm at least $p$, since multiplication by $z$ on $O$ is singular modulo $p$. Hence for a sufficiently small fixed $\epsilon>0$,

~~~math
                       W(m)<\epsilon p\quad\Longrightarrow\quad D\ge m . \tag{3}
~~~

Indeed every collision then holds over $O$, where the displayed direct decomposition separates the $k$ subsums.

We next prove for a sufficiently large fixed $A$ that

~~~math
                       W(m)>A p\quad\Longrightarrow\quad F\le m,       \tag{4}
~~~

even with independent central counts in each class. Use the [central box for a hyperbolic unit](thickness-and-full-density-for-hyperbolic-units.md#statements) or the [central box with a unit-circle conjugate](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) at $\beta$. Both apply since $H<1/400$. For each $j$, fix an integer $t_j$ within $c_0m$ of $m/2$. Let $h_m=(1+\beta+\cdots+\beta^{m-1})/2$. Those results give all elements $z_j$ of

~~~math
    t_j+(\beta-1)\mathbb Z[\beta],\qquad
    |\sigma(z_j-h_m)|\le c_0 R_\sigma(m)\quad\text{for every }\sigma,
~~~

as sums with exactly $t_j$ ones at $\beta$, for sufficiently small fixed $c_0>0$. The radii agree since $|\sigma\beta|=|\sigma\gamma|^k$.

Consequently the allowed sums at $\gamma$ include all points of

~~~math
   \sum_{j\lt k}\gamma^j t_j+(\beta-1)O
~~~

in the box of radii $c_1R_\sigma(m)$ around $\sum_{j<k}\gamma^j h_m$, for some $c_1>0$. Indeed at each embedding of $\mathbb Q(\beta)$ the $k$ extensions to $\mathbb Q(\gamma)$ give a fixed invertible Vandermonde matrix on the $k$ components. The radii coincide at those extensions. Apply the inverse and take $c_1$ small enough for the preceding bounds.

Let $\mathfrak p$ be the kernel of reduction on $O$. Since $g^k\ne1$ for large $p$, the ideal $(\beta-1)O$ maps onto the field. Each prescribed field value therefore cuts out a nonempty coset of the lattice

~~~math
                       \Lambda=(\beta-1)O\cap\mathfrak p
~~~

within the indicated translate. Divide each embedding coordinate by $R_\sigma(m)$, using one complex plane for each pair. The resulting lattice has covolume $C_\gamma p/W(m)$ since $[(\beta-1)O:\Lambda]=p$. Every nonzero vector has Euclidean norm at least $(p/W(m))^{1/d}$ by the absolute norm bound. Minkowski's second theorem bounds its last successive minimum by $O_\gamma((p/W(m))^{1/d})$. Indeed the product of all $d$ minima is at most a constant times the covolume and the first $d-1$ have the indicated lower bound. Rounding in a basis of $d$ independent vectors of this size gives the same upper bound for the covering radius, even if they generate only a sublattice. Taking $A$ large enough gives (4) for every permitted count vector.

Finally put

~~~math
                  m_*=\frac{\ln p-s\ln\ln p}{kH}.
~~~

For $`m=m_*+O(1)`$ one has $`W(m)/p=(1+o(1))(kH)^{-s}e^{kH(m-m_*)}`$. Taking fixed offsets in (3) and (4) gives $`D=m_*+O(1)`$ and $`F=m_*+O(1)`$. Increasing $C$ gives (4) at $D+C$ for all inputs under consideration. Since $`m_*/n\to(\ln 2)/(kH)\in(a,b)`$, this proves (2).
