# Tensor expansion for large subsets of several ordinary words

Take $t$ ordinary binary readings in the same prime field. Impose any condition on the resulting tuple of distinct values. Even if this couples all $t$ readings, one still gets an expansion estimate in almost $td$ dimensions whenever the condition loses a small fraction of the log count and the word is long enough relative to the degree $d$.

We give a finite estimate, a bound for many invertible matrices, and a [consequence within one word](#disjoint-masks-inside-one-word). The last bound applies to masks of different sizes and arbitrary shapes. It measures how much the log count has to drop on the masks in order for their independent sum to fit in the original word.

## A finite estimate

Let $\beta$ be an algebraic unit of degree $d$, $H=\ln M(\beta)$ and $O=\mathbb Z[\beta]$. Use a unital homomorphism from $O$ to a prime field $\mathbb F_p$ sending $\beta$ to $y$. At width $n$ put

~~~math
 \begin{gathered}
     A=\left\{\sum_{j=0}^{n-1} b_j y^j:b_j\in\{0,1\}\right\},
       \qquad B=|A|,\qquad S=\ln B,\qquad \lambda=S/d,
     \\ L=nH/d+\ell,\qquad \ell=\ln(32nd),\qquad
     K=\left\lfloor\frac{(p e^{-nH})^{1/d}}{2n}\right\rfloor .
 \end{gathered}
~~~

Assume $K\ge2$. Let $t\ge1$ and $N=td$. For an integer $1\le m\le N$ define

~~~math
    \eta=\frac{1-e^{-N\ell}}{\binom N m},\qquad
              \delta=\frac{2tn\ln 2}{mK}.
~~~

**Theorem 1.** Suppose $E\subseteq A^t$ satisfies

~~~math
                  \ln|E|\ge (m-1)L+N(\ell+\ln 2).                    \tag{1}
~~~

Then for any nonempty $X\subseteq\mathbb F_p^t$ and invertible $t$ by $t$ matrix $T$ over the field,

~~~math
        \boxed{\displaystyle
          |X+TE|^{1/m}\ge e^{-\delta}
                        \left(|X|^{1/m}+(\eta|E|)^{1/m}\right).}       \tag{2}
~~~

Consequently, for any list of $k$ matrices $T_i$ of this type and any subsets $E_i$ satisfying (1) with the same $m$,

~~~math
       \boxed{\displaystyle
          \left|\sum_{i=1}^k T_i E_i\right|^{1/m}
              \ge e^{-k\delta}\eta^{1/m}\sum_{i=1}^k |E_i|^{1/m}.}    \tag{3}
~~~

Start with $`X=\{0\}`$ and iterate (2). This applies to a matrix of $k$ disjoint column bases with one allowed set of tuples per basis. They may all be the same. The restriction to each $E_i$ is arbitrary, with the choices for different bases independent.

### When the exponent is close to the full dimension

Suppose $0<H\le\tfrac12\ln(49/48)$ and $\ell=o(\lambda)$. By the norm test below the binary readings agree with the ones at $\beta$. The [binary volume bound (8)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) therefore gives $nH\le S$, so $L\le\lambda+\ell$.

Suppose $|E_i|\ge B^{(1-\epsilon)t}$ for all $i$, with $0\le\epsilon\le 1/2$. Put

~~~math
     m=\left\lceil N\frac{(1-\epsilon)\lambda-\ell-\ln 2}
                                    {\lambda+\ell}\right\rceil,
        \qquad \tau=\epsilon+\frac{2\ell+\ln2}{\lambda}.
                                                                        \tag{4}
~~~

This gives (1) for sufficiently large $\lambda$, and $1-m/N\le\tau$. Write $h(a)=-a\ln a-(1-a)\ln(1-a)$ with $0\ln0=0$. Then

~~~math
          -\frac{\ln\eta}m
              \le \frac{h(1-m/N)+2e^{-N\ell}/N}{m/N} .
~~~

This follows from the elementary binomial bound $\binom N m\le e^{Nh(m/N)}$. For $\epsilon=o(1)$ we have $m\sim td$ and $\eta^{1/m}=1-o(1)$, uniformly even for varying $t$. Only the error $\delta$ is paid at each addition in (3).

For example, at the bit length $n=\lceil\log_2p\rceil$ with $d\le n$ and $\ln n=o(\lambda)$, the same conclusions hold and $\delta\le e^{-n/(2d)}$ eventually. Indeed $\lambda\le n\ln 2/d$, so $n/d\gg\lambda$ and $\ln n=o(n/d)$. Thus $K\ge e^{0.6n/d}$ eventually by $H<0.011$, and (4) has $m\ge N/3$. In particular for $\epsilon=o(1)$, even $k\le e^{n/(3d)}$ such sets satisfy

~~~math
     \left|\sum_i T_i E_i\right|^{1/m}
                             \ge (1-o(1))\sum_i|E_i|^{1/m}.
~~~

These hypotheses apply at the [selected near-minima and scales (3)](a-rational-base-with-a-larger-first-crossing-abel-mean.md#the-test-in-the-prime-field) under failure of uniform growth. The [tensor bound for complete sets](tensor-expansion-from-disjoint-column-bases.md#expansion-at-the-prime-bit-length) works without the long-word condition $\ln n=o(S/d)$.

## Integer coordinates on the readings

Write $A_0$ for the ordinary binary readings at $\beta$. We use an injective additive map $O\to\mathbb Z^d$ in which each coordinate of $A_0$ takes at most $e^L$ values.

Use the real embedding space with complex coordinates in conjugate pairs and sum of squared absolute values over all $d$ embeddings for the squared norm. Divide each coordinate $\sigma$ by $\max(1,|\sigma\beta|)^n$. The image $\Lambda$ of $O$ is a lattice since the powers through $d-1$ give a Vandermonde basis before scaling. Each nonzero lattice vector has length at least

~~~math
                      R=\sqrt d\,e^{-nH/d}
~~~

by the nonzero integral norm and the arithmetic-geometric mean inequality. The readings have length at most $n\sqrt d$ after scaling.

We include the elementary transference calculation. Put $a=3\sqrt d/R$ and $`\rho_a(v)=\exp(-\pi\|v\|^2/a^2)`$, with a sum understood on a set. By disjoint balls of radius $R/2$ the number of lattice points of length below $(j+1)R$ is at most $(2j+3)^d$. Hence

~~~math
       \rho_{1/a}(\Lambda\setminus\{0\})
          \le\sum_{j\ge1}(2j+3)^d e^{-9\pi d j^2}<1/2 .
~~~

Poisson summation on any translate of the dual gives

~~~math
      \rho_a(\Lambda^*+v)\ge \tfrac12 a^d\det\Lambda,
       \qquad
      \rho_{\sqrt2 a}(\Lambda^*+v)\le 2(\sqrt2 a)^d\det\Lambda .
~~~

Every such translate meets the ball of radius $`2\sqrt d\,a`$. Otherwise the first sum is at most $e^{-2\pi d}$ times the second. Consequently dual vectors of length at most $`5\sqrt d\,a`$ span. If their span were proper, take a vector of length $`3\sqrt d\,a`$ perpendicular to it and a dual point within $`2\sqrt d\,a`$ of that vector. The dual point would have to be both inside and outside the span.

Pair with $d$ independent such dual vectors. Each resulting integer coordinate of a reading has magnitude at most $15nd e^{nH/d}$, proving the claim. Surjectivity of this coordinate map is unnecessary.

## Compression in only the needed directions

The following argument works for any finite nonempty $U,V\subseteq\mathbb Z^N$. Assume $V$ satisfies the size inequality (1) and each of its coordinate projections has at most $e^L$ values. Then

~~~math
              |U+V|^{1/m}\ge |U|^{1/m}+(\eta |V|)^{1/m}.              \tag{5}
~~~

We use [coordinate compression](a-rational-base-with-a-larger-first-crossing-abel-mean.md#almost-full-dimension-in-the-sum-of-two-classes). In one coordinate replace every nonempty fiber of size $l$ by $0,\ldots,l-1$ in both sets. Over fixed remaining coordinates the new sum fiber is a union of initial intervals. Its largest contributing interval has size at most the original sum fiber size by the one-dimensional sum inequality. Compressing successively in every coordinate therefore gives sets $U',V'$ of the same individual sizes with $|U'+V'|\le |U+V|$. They are closed under coordinatewise decreases down to zero since nested fibers remain nested on subsequent compressions. The coordinate size bounds for $V$ persist.

At most $2^N e^{(m-1)L}\le e^{-N\ell}|V|$ elements of $V'$ have fewer than $m$ positive coordinates, by counting the possible supports. Thus there are a set $I$ of $m$ coordinates and $V''\subseteq V'$ with $|V''|\ge\eta|V|$ positive throughout $I$. By downward closure,

~~~math
               U'+V'\supseteq U'+V''+\{0,-1\}^I ,
~~~

where the added cube has zeros off $I$. Apply [the cube inequality (2), including its multiple coset version](tensor-expansion-from-disjoint-column-bases.md#an-auxiliary-alphabet-and-a-local-count) to the lattice on $I$. Explicitly, choose a largest fiber of $U'$ off $I$ and one of $V''$, with sizes $a^m,b^m$. Adding any $U'$ fiber of size $u^m$ to the second chosen fiber and the cube gives at least $(u+b)^m$ points by thickening with unit cells in those $m$ coordinates and applying Brunn–Minkowski. Different first fibers have disjoint outputs off $I$. Since $u+b\ge (a+b)u/a$, the total size to the power $1/m$ is at least $(a+b)|U'|^{1/m}/a$. Exchanging the roles gives at least $(a+b)|V''|^{1/m}/b$. The maximum of these two bounds is at least $|U'|^{1/m}+|V''|^{1/m}$. This proves (5). Restricting the thickening to $I$ keeps coefficient one on the entire contribution from $U$.

## Transfer to a prime field

For $j\ge1$ use $jA_0$ for the sum of $j$ copies in $O$. Every comparison in $K A_0$ is preserved under reduction. Indeed any nonzero difference has log absolute norm at most $d\ln(Kn)+nH<\ln p$ and therefore cannot reduce to zero. In particular $|A_0|=B$ and $E$ has a unique lift $E_0\subseteq A_0^t$.

Write $J=\lfloor K/2\rfloor$. The digits from zero through $K$ are covered by two translates of the digits from zero through $J$. Hence $|K A_0|\le2^n |J A_0|$. Telescoping supplies some $J\le j<K$ such that for $W=jA_0$,

~~~math
              \ln(|W+A_0|/|W|)\le 2n\ln2/K.
~~~

It suffices to treat $T$ equal to the identity by applying $T^{-1}$ to $X$. As in the [local count](tensor-expansion-from-disjoint-column-bases.md#an-auxiliary-alphabet-and-a-local-count), for every $z\in\mathbb F_p^t$ let

~~~math
             X_z=\{u\in W^t:z+\bar u\in X\}
~~~

with bars denoting reduction. Then $|X_z|\le|X|$ by injectivity, and $\sum_z |X_z|=|W|^t |X|$. Use the integer coordinates above on each of the $t$ factors. For nonempty $X_z$ apply (5) with $U=X_z$ and $V=E_0$, obtaining

~~~math
              |X_z+E_0|\ge |X_z|
                     \left(1+(\eta |E|/|X|)^{1/m}\right)^m .
~~~

Summing over $z$ gives at most $|W+A_0|^t |X+E|$, since a counted pair consisting of $z$ and $u'\in X_z+E_0$ is determined by $u'$ and $z+\bar u'$. This proves (2).

## Disjoint masks inside one word

Use any finite list of nonempty $E_i\subseteq A^t$ as above. In each component $j$ of a tuple, let the entries of $E_i$ use only a prescribed set $`I_{ij}\subseteq\{0,\ldots,n-1\}`$ of positions. Require that for each fixed $j$ the $I_{ij}$ are pairwise disjoint over $i$. Within a given $E_i$ any dependencies between the components are allowed. For each $i$ put

~~~math
                  g_i=\frac{tS-\ln|E_i|}{td}\ge0 .
~~~

If (1) holds throughout the list, then

~~~math
                \boxed{\displaystyle
                       \sum_i e^{-(N/m)g_i}\le\eta^{-1/m}.}             \tag{6}
~~~

Indeed in the order the sum of the lifted sets lies in $A_0^t$, because the positions are disjoint in each component. A lifted entry has a representative on its prescribed mask by injectivity on $A_0$. Start with one lifted set and iterate (5) with no modular error. The resulting lower bound $\eta^{1/m}\sum_i |E_i|^{1/m}$ is at most $B^{t/m}$. This proves (6) without any bound on the number of masks.

Here is one quantitative interpretation. Assume $0<H\le\tfrac12\ln(49/48)$ and $\ell=o(\lambda)$. Take any $G\ge0$ with $G=o(\lambda)$. For the portion with $g_i\le G$ use (4) with $\epsilon=G/\lambda$. Then

~~~math
      \sum_{g_i\le G} e^{-g_i}
          \le \exp\left(\frac{\tau G+h(\tau)+2e^{-N\ell}/N}{1-\tau}\right)
                       \qquad(\tau<1/2).                            \tag{7}
~~~

In particular for $G(G+\ell)=o(\lambda)$ the sum is at most $1+o(1)$. More generally if every member of a list of length $k$ has $g_i\le G=o(\lambda)$, (6) gives

~~~math
           \frac1k\sum_i g_i
                  \ge (1-\tau)\ln k-h(\tau)-2e^{-N\ell}/N .
~~~

This follows by Jensen's inequality. For $t=1$, if all $k$ masks retain log counts $S-o(S)$, their average loss is at least $(1-o(1))d\ln k$ for $k\ge2$, including growing $k$. This also applies after passing to arbitrary subsets on the masks that meet the same size hypothesis.

In particular, still under $0<H\le\tfrac12\ln(49/48)$ and $\ell=o(\lambda)$, take $t=1$ and any collection of disjoint **nonempty** masks $I_i$. Write $B(I_i)$ for the number of readings on the mask. For an absolute constant $C$ we have

~~~math
   \boxed{\displaystyle
    \sum_i\left(\frac{B(I_i)}B\right)^{(1+C\ell/\lambda)/d}
                               \le 1+o(1) .}                         \tag{8}
~~~

There is no lower bound on the sizes of the separate sets in (8). Indeed there are at most $n$ masks. Their contribution with $g_i>2\ln n$ is at most $1/n$. For all the others apply (6) with $G=2\ln n$ in the choice of (4). Then $N/m\le1+C\ell/\lambda$ and $\eta^{-1/m}=1+o(1)$. If $\ell^2=o(\lambda)$, equation (7) and the same split allow the exponent in (8) to be exactly $1/d$.

These estimates leave open a uniform positive lower bound for $S/n$. In particular the one-word estimate allows a loss of order $d\ln k$ when splitting into $k$ equal residue classes.
