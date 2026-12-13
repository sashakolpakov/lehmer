# Which competing integral factors can survive sign changes on a fixed-distance edge

From $K$ consecutive pairs of sites choose exactly $j$ pairs uniformly. On each active pair choose one of its three nonempty supports uniformly and assign independent fair signs to the chosen sites. Write $P$ for the resulting integral polynomial. Take $j\ge1$, so every edge polynomial is nonzero. A primary constraint $C$ may be $P(x)=0$ at a specified nonzero field element, or $Q\mid P$ for a prescribed integral unit polynomial. Write $B=\Pr(C)>0$.

Let $R$ be a nonzero signed polynomial satisfying the primary relation, so $R(x)=0$ in the first case and $Q\mid R$ in the second. Use any arrangement of $t$ shifts $T^{2h}R$ in the word with disjoint sets of occupied **pairs**. Let $u$ count the occupied pairs of $R$, let $w$ count its occupied sites, and put

$$
          v=j/K,\qquad \lambda=2(v/3)^u\,2^{-w}.
$$

For any monic irreducible integral unit polynomial $F$ and integer $a\ge1$ with $F^a\nmid R$, at the same primary constraint

$$
        \Pr(F^a\mid P\ \vert\ C)
           \le \frac{C_0}{\sqrt{1+\lambda t}}
                       +\frac{K+1}{B}\,e^{-\lambda t/8}.              \tag{1}
$$

Here and below a divisibility relation inside a probability is an event. If $v$ is bounded below, $w$ is bounded and the span after alignment occupies at most $(1-\epsilon)K$ pairs, a packing has $\lambda t\gg_{v,w,\epsilon} K$. Thus a fixed positive fraction of collisions with a factor $F^a$ missing from this witness forces $B\le O(K)e^{-cK}$. For the prescribed prime test $j=\lfloor2K/3\rfloor$, $x\ne0,\pm1$ and $K=\lfloor n/2\rfloor$, the ordinary support then has size at least $e^{c'K}$ by the fixed-distance comparison. In particular if two factors, or two specified powers, each occur on a positive fraction of a subexponentially rare primary return, **every** bounded-weight witness in this span range must contain their integral least common multiple for sufficiently large $K$. There is no restriction on how their reductions modulo two intersect. [Ordinary support from this edge law, (7)](one-prescribed-even-number-of-nonzero-blocks-detects-full-word-collisions.md)

## Exposing the signs that can still change

On each packed translate reveal its entire configuration on the occupied pairs, except that the configurations $+T^{2h}R$ and $-T^{2h}R$ are reported as one outcome. This tests the other digit in a pair as well when $R$ uses only one digit of that pair. Reveal the full configuration on the remaining pairs. Suppose $r$ of the translates yield the ambiguous outcome. Conditional on the disclosure, their orientations are independent fair signs. Both alternatives have the same support, the same activity count and the same primary contribution. Conditioning also on $C$ leaves this statement valid.

To estimate $r$, first activate pairs independently with probability $v$. Each translate yields the ambiguous outcome with probability $\lambda$ and the $t$ events are independent. A binomial lower-tail estimate bounds $\Pr(r<\lambda t/2)$ by $e^{-\lambda t/8}$. The total number of active pairs has mode $j$, of probability at least $1/(K+1)$. Conditioning on this count gives the required edge law. Conditioning further on $C$ proves the second term of (1). For the packing claim, if $b$ is one plus the last occupied pair index starting at zero, there are $K-b+1$ available even shifts. Two of them conflict only if their difference is a nonzero difference of two occupied pair indices. The conflict graph has degree at most $u(u-1)$, giving $t\ge(K-b+1)/(1+u(u-1))$ by greedy selection. A witness may always be presented starting at its first site when $x\ne0$ or the prescribed $Q$ has unit constant coefficient.

Let $m$ be the exponent of $F$ in $R$ and suppose a signing passes $F^{m+1}\mid P$. Comparing any two passing signings shows that their free signed sums $\sum_h\varepsilon_h T^{2h}$ agree modulo $F$, since all their differences were multiplied by $R$. Conversely this agreement keeps the same remainder modulo $F^{m+1}$. Thus, when there is any passing signing, the conditional probability equals the probability of one specified value of the $r$ free signed powers in $\mathbb Z[T]/F$. For $a>m+1$ it is bounded above by the same probability. This argument also detects an extra copy of the primary factor and works at a cyclotomic $F$.

All the powers are nonzero in the torsion-free additive group $\mathbb Z[T]/F$. Choose a real linear functional nonzero on this finite list and reverse signs where needed to make its readings positive. The subsets attaining any prescribed signed sum form an antichain. Counting these subsets on the chains obtained by exposing a random permutation of the sites bounds their fraction by $2^{-r}\binom r{\lfloor r/2\rfloor}$. This is $O(1/\sqrt{1+r})$. On $r\ge\lambda t/2$ this proves the first term of (1).

## Removing all competing factors from two observed edges

For any first nonzero signed polynomial $P_1$ in the same width, let $G$ be its monic gcd with a fresh edge $P_2$ drawn under $C$, after removing powers of $T$. For $0<\eta\le1$, with $r$ measured on $P_2$ as above, one has

$$
             \Pr(G\nmid R,\ r\ge\eta K\mid C)
                                  \le C_\eta K^{-1/2}.                 \tag{2}
$$

In particular if $\lambda t\ge2\eta K$,

$$
             \Pr(G\nmid R\mid C)
                 \le C_\eta K^{-1/2}+(K+1)e^{-\lambda t/8}/B.         \tag{3}
$$

The bounds hold for **every** first edge, including an independent sample conditioned on $C$. One can apply (2) at an actually observed count even when the binomial tail in (3) is uninformative: for every disclosure with $r\ge\eta K$, the same bound holds over its still fair orientations. Earlier estimates for two ordinary binary collisions controlled excess degree or Mahler measure and isolated the noncyclotomic part at degree records. Here a supplied signed relation controls divisibility of the entire gcd, including cyclotomic factors and their multiplicities, in the prescribed-distance law. [Two ordinary collisions and their common factor](which-factor-two-ordinary-binary-collisions-recover.md) · [One signed relation and the ordinary joint collision rate](how-one-signed-relation-changes-the-joint-collision-rate.md)

To prove (2), fix a disclosure with $r\ge\eta K$. Let $d=\deg F$ for an irreducible factor of $P_1$ after stripping its initial monomial. The exponents of the ambiguous shifts are distinct in $[0,2K)$. Divide this interval into $L=\lceil2K/d\rceil\le4K/d$ cells of length at most $d$. Cells of occupancy at least $r/(2L)$ contain together at least $r/2$ exponents. There are therefore at least $l\ge r/(2d)$ such cells, each offering at least $b=\lceil r/(2L)\rceil\ge\eta d/8$ sites. In a cell any selected powers belong to a single integral basis of $\mathbb Z[T]/F$, because multiplication by $T$ is unimodular.

For any specified value of the free signed sum modulo $F$, Fourier inversion on the character torus bounds its atom by the integral of the product of the absolute cosines over the selected sites. Use $b$ sites from each of the $l$ cells. Hölder's inequality with exponent $l$ bounds the integral by

$$
          \left(\int_0^1|\cos(2\pi z)|^l\,dz\right)^b
                    \le (C/\sqrt l)^b.                                \tag{4}
$$

The coordinates in each individual basis are independent Haar phases. The scalar moment bound follows by integrating a Gaussian majorant around each maximum of the absolute cosine. Using just one such cell and conditioning on every other sign also bounds the atom by $2^{-b}$, since its selected powers are linearly independent over the rationals.

Fix $D_\eta=\lceil160/\eta\rceil$. For $D_\eta\le d\le\sqrt K$, $l\ge\eta\sqrt K/2$ and, for sufficiently large $K$ in terms of $\eta$, $C/\sqrt l\le K^{-1/5}$. Thus each such factor survives in excess of its exponent in $R$ with probability at most $K^{-4}$. For $d>\sqrt K$ use $2^{-b}\le2^{-\eta\sqrt K/8}$. There are fewer than $2K$ distinct factors of the first word, so their total contribution is $O_\eta(K^{-1/2})$.

For $d<D_\eta$ only a bounded number of different factors can occur, uniformly in the width and in the first word. Indeed all roots of a nonzero signed polynomial have modulus strictly below two, by bounding its leading term against the preceding finite geometric sum. A monic factor of degree $d$ then has each coefficient of absolute value at most $3^d$ by elementary symmetric functions. Sum the antichain bound $O(1/\sqrt r)$ over this fixed catalogue. To have $G\nmid R$ at least one factor $F$ of the first word must survive to exponent $1+\operatorname{ord}_F R$ in the second word. This proves (2), and (3) follows from the disclosure tail.

For a fixed finite list of primary-null witnesses $R_i$, apply (3) to each witness on the same second edge and add the failure probabilities. With this probability of failure, $G$ divides $\gcd_i R_i$ after initial monomials are stripped. The separate packings need not be disjoint from one another. If $C$ is exact divisibility by $Q$ and the witness gcd is precisely $Q$, two independently sampled edges isolate $Q$ including its exact multiplicities. For a modular $C$ where $Q$ divides a fraction at least $1-\delta$ of returning edges, the same conclusion pays an additional $2\delta$. At slow marks where no suitable short signed witness is available, these bounds do not supply it. The uniform growth question remains open there.
