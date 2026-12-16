# How many differences can be powers of a slow original multiplier?

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Let $Y_n(x)$ be the number of subset sums of $1,x,\ldots,x^{n-1}$, and put $g=(\log Y_n(x))/n$. For a set $E\subseteq\mathbb F_p$ of $m\ge1$ elements and an interval $I$ of integer exponents, let $e_I(E)$ count the unordered pairs of distinct elements of $E$ whose difference, in one of the two orders, is $x^j$ for some $j\in I$. The arguments below hold for arbitrary starting exponents. The span $L$ is the difference of the largest and smallest exponents.

For each integer $2\le s\le32768$, set $B_s=(8s)^{4s^4(2s+1)}$. If $n\ge256$ and $L\le n$, then

~~~math
 e_I(E)>m\bigl(2^{s-1}+(B_s m)^{1/s}\bigr)
                    \quad\Longrightarrow\quad Y_n(x)>e^{n/55}.           \tag{1}
~~~

For example one may take $E$ to be roots of short signed relations, or just the endpoints actually used to witness different powers. The same bound applies if every witnessed power occurs as a difference only once. For each fixed $s\ge2$ and $C>0$, the displayed numerical threshold on $e_I(E)$ also implies $Y_n(x)>\exp(c(s,C)n)$ when $L\le Cn$ at all sufficiently large eligible primes. Thus an observed pair count at least $m^{1+\epsilon}$ for a growing $m$, with fixed $\epsilon>0$, gives an exponential lower bound by taking $s>1/\epsilon$. The constants from the unit-equation theorem in (1) are large. A smaller explicit condition for distinct differences appears below.

## Short paths with the same endpoints

If $g\le1/55$, the all-prime inverse theorem supplies a monic irreducible reciprocal unit polynomial $P$ of degree $d$ with $P(x)=0\pmod p$, a nontorsion root $\alpha$, $d\le(\log p)/12$, and $H=\log M(P)<3/160$. If a polynomial $W$ that vanishes at $x$ modulo $p$ has degree at most $L$ and coefficient one-norm at most $b$, then

~~~math
                  d\log b+LH<\log p\quad\Longrightarrow\quad P\mid W.  \tag{2}
~~~

Indeed a nonzero resultant would be divisible by $p$ and have absolute value at most $b^d e^{LH}$. This includes differences between signed sums in which some exponents recur or cancel. For $L\le n$, $2s\le2^{16}$, the displayed inequality holds with $b=2s$, using $\log p\ge(n-1)\log2$. For arbitrary fixed $s,C$ and $L\le Cn$, one can ensure it with $g<c(s,C)$ by the simultaneous inverse bounds $H\ll g$, $d/n\ll g/\log(1/g)$. [Fixed constants and the resultant lift](four-odd-coefficients-and-binary-growth-at-the-original-prime.md#applying-the-criterion-at-the-given-prime) · [Simultaneous inverse bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

On $E$ join precisely the pairs counted by $e=e_I(E)$. Choose one sign and exponent for one direction of each edge, and use the opposite sign in reverse. With $J=\min I$, divide each displacement by $x^J$. All resulting labels $\pm x^{j-J}$ have exponents in $[0,L]$. If $e>0$, repeatedly deleting vertices of degree strictly less than $e/m$ leaves a nonempty subgraph with minimum degree $\delta\ge e/m$. Otherwise fewer than $e$ edges would have been deleted in removing all $m$ vertices.

Count length-$s$ paths for which no nonempty subset of the directed labels sums to zero modulo $p$. At a partial path of length $i<s$, at most $2^i$ values for the next directed label would create a zero subsum. A vertex has at most one neighbor for each directed displacement. The nonempty-subsum condition also excludes a repeated vertex. If $\delta>2^{s-1}$ there are therefore at least $(\delta-2^{s-1})^s$ such paths from each vertex of the subgraph.

Fix both endpoints of such a path. Its signed polynomial sum evaluated at $x$ is the endpoint difference divided by $x^J$. The difference of the sums of any two such paths has degree at most $L$, coefficient one-norm at most $2s$, and vanishes at $x$. By (2), all paths with these endpoints have the same signed sum $w$ at $\alpha$. This $w$ is nonzero and every nonempty subsum is nonzero at $\alpha$, since reduction by $\alpha\mapsto x$ recovers the corresponding nonzero sums in $\mathbb F_p$.

The native ordered path labels belong to $\Gamma^s$ with $\Gamma=\langle-1,\alpha\rangle$. This product group has rank $s$. The quantitative unit-equation theorem of Amoroso and Viada bounds the number of nondegenerate solutions of $w^{-1}(z_1+\cdots+z_s)=1$ in this group by $B_s$, uniformly over the field, $\alpha$ and $w$. The native labels and the starting point determine the modular path, by reducing the labels and multiplying by $x^J$. There are at most $m$ possible endpoints. Consequently $(\delta-2^{s-1})^s\le mB_s$ whenever $\delta>2^{s-1}$. This proves (1). The path counting follows Schwartz's multiplicative-group argument; (2) allows it on the original finite cyclic group without constructing a characteristic-zero copy of the full vertex set. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27) · [Schwartz, §2](https://arxiv.org/abs/1211.4948)

For growing $m$ put $s=\lceil(\log m/\log\log m)^{1/5}\rceil$. The proof only needs $d\log(2s)+LH<\log p$. Whenever this holds, $\log B_s=O(s^5\log(2s))$ gives

~~~math
            e_I(E)\le m\exp\bigl(O((\log m)^{4/5}(\log\log m)^{1/5})\bigr).
~~~

For instance take $L\le Cn$ and let $E$ be any subset of the roots of signed word differences of width $t\le g^{-A}$ for fixed $A,C$ along $g\to0$. There are at most $t3^t$ such roots, so $\log(2s)=O_A(\log(1/g))$. The simultaneous inverse gives $d\log(2s)+LH=O_{A,C}(gn)<\log p$ eventually. This controls the total number of witnessed pairs even when their exponents differ from pair to pair.

## A small constant when the displacements are distinct

Suppose that a set of $h$ distinct powers in an exponent interval of span $L\le32n$ belongs to $E-E$. For $n\ge256$,

~~~math
                  h>\tfrac12 m\sqrt{m-1}
                   \quad\Longrightarrow\quad Y_n(x)>e^{n/55}.           \tag{3}
~~~

Select one ordered witnessing edge and one exponent for each distinct power. If $g\le1/55$, (2) holds with $b=4$, $L=32n$, since $d\log4+32nH\le (\log4)(\log p)/12+3n/5<\log p$. Two opposite orientations on one unordered edge would give a two-term signed relation with distinct exponents. A triangle or a four-cycle would give a signed relation with three or four distinct exponents, respectively. In each case subtract the least exponent and use (2). For the resulting complex equality write $u_i=\epsilon_i\alpha^{j_i}$ with $\epsilon_i\in\{1,-1\}$. Reciprocity gives both $\sum u_i=0$ and $\sum u_i^{-1}=0$, because the inverse of a sign equals itself. Two opposite terms would force a nonzero power of $\alpha$ to equal $1$ or $-1$. For three terms the elementary symmetric functions $e_1,e_2$ vanish, so the three cubes are equal, also impossible. For four terms $e_1,e_3$ vanish, so $\prod_i(T-u_i)$ is even and the terms can be paired with their negatives. This again contradicts distinct exponents and nontorsion.

The resulting simple graph has girth at least five. A pair of adjacent vertices has no common neighbor, and any other pair has at most one. Hence $\sum_v\deg(v)(\deg(v)-1)\le m(m-1)-2h$, and Cauchy–Schwarz gives $4h^2\le m^2(m-1)$. This proves (3).

## Spacing of the powers in differences of short-relation roots

Let $E_t$ consist of the nonzero residues that are roots of a nonzero signed binary word difference of width $t$. Removing an initial monomial and adjusting the leading sign gives a monic integer polynomial of degree less than $t$ and constant term $\pm1$. Every complex root $b$ of every such polynomial satisfies $1/2\le |b|\le2$ by the geometric series bound and reversal.

Fix $A>0$. Along any eligible sequence with $g\to0$ and $2\le t\le g^{-A}$, take the source $P,d,H$ above from the simultaneous inverse. If $j<j'$ and both $x^j,x^{j'}$ belong to $E_t-E_t$, then eventually

~~~math
         j'-j\ \ge\frac{\log p/m_0-d\log8}{H},\qquad m_0=t^4.         \tag{4}
~~~

One can take $m_0=t^3$ if the two representations have a common endpoint, including opposite orientations there. In particular if $t^4g=o(\log(1/g))$, the spacing is at least $(\log2-o(1))n/(t^4g)$. Every moving interval of span $L$ then contains at most one plus $L$ divided by this spacing many represented indices. The same statements use $t^3$ for hits with a fixed endpoint in $E_t$.

To prove (4), choose algebraic roots $b,c,b',c'$ of the respective signed polynomials reducing to the four observed endpoints at one fixed place above $p$. Such lifts exist by factoring the monic polynomials in $\overline{\mathbb Q}_p$. In case an endpoint coincides, choose the same polynomial and lift for both occurrences. Put $v=b-c$, $u=b'-c'$. Their reductions are $x^j,x^{j'}$, hence both are nonzero. The number of simultaneous Galois conjugates of the tuple is at most $m_0$. The product over that orbit of $v^\sigma T-u^\sigma$ is a nonzero integer polynomial $D$ of degree at most $m_0$, coefficient one-norm at most $8^{m_0}$, and $D(x^{j'-j})=0\pmod p$.

If $D(\alpha^a)=0$ for $a=j'-j$, put $K=\mathbb Q(\alpha^a)$, of degree at most $m_0$. The relative norm $\beta=N_{\mathbb Q(\alpha)/K}(\alpha)$ is a nontorsion unit, since $\beta^a=(\alpha^a)^{[\mathbb Q(\alpha):K]}$. Multiplying the absolute values over the embeddings above each embedding of $K$ gives $\log M(\beta)\le H$, because these absolute values of $\alpha$ agree on each fiber. Voutier's lower bound in degrees at most $m_0\le g^{-4A}$ and bounded-degree finiteness give $\log M(\beta)\gg_A (\log(1/g))^{-3}$. This contradicts $H\le g+O(e^{-c/g})$ for sufficiently small $g$. Therefore $\operatorname{Res}(P,D(T^a))$ is a nonzero integer divisible by $p$. Its logarithm in absolute value is at most $m_0(d\log8+aH)$, proving (4). [Degree cutoff from the relative norm](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Voutier, Corollary 2](https://arxiv.org/abs/1211.3110)

Even an arbitrary translate $y$ admits the three-root bound if $y-x^{j+ia}\in E_t$ for $i=0,1,2$ and the three powers are distinct. For those three roots $z_i$ modulo $p$, one has $x^a=(z_2-z_1)/(z_1-z_0)$. Applying the same orbit argument gives (4) with $j'-j=a$ and $m_0=t^3$. Whether the represented differences or translates occur often enough at every eligible multiplier to force a uniform positive exponent remains open.
