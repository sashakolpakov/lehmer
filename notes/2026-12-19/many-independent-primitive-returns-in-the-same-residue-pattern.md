# Many independent primitive returns in the same residue pattern

We combine the [marked bit test](one-marked-bit-and-any-second-residue-class.md) and the [rank bound for primitive returns](counting-the-shapes-of-primitive-signed-returns.md#residues-and-rank). If the ordinary growth exponent can go to zero, then for **every** second residue class there must be a family of primitive signed returns that survives the following deletion rule. For nearly every stride in a prescribed interval, each surviving return must have exponentially many companions with the same residues and signs. These companions must themselves survive, and within that pattern one can form exponentially many disjoint systems of linearly independent rows.

The family also accounts for a large matching of ordinary binary words. This prevents a few exceptional words with many possible moves from giving the conclusion.

## Statement

Use the notation $p,n,x,R,r,a,B,C,E$ of the [two-row experiment](one-marked-bit-and-any-second-residue-class.md#the-finite-test). Write $H$ for the log Mahler measure of its lifted unit $\beta$. Assume in addition that every positive power of $\beta$ has the same degree. If uniform exponential growth fails, the [strict record construction](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#proof-of-the-fixed-stride-criterion) gives such inputs with $R\to0$. We work along these or any such inputs with $w=rR\to0$. The estimates are uniform in $1\le a<r$.

A return has distinct sites in $C\cup E$ with signs $\pm1$ and sum zero at $x$. Require the following.

* Site zero has sign $+1$, and some site lies in $E$.
* No nonempty proper signed subsum is zero, with the signs inherited from the return.

All these conditions also hold at $\beta$, and conversely, by the lift through length $n$. Write $k$ for the number of sites including zero. For a positive multiple $q$ of $r$, order the other $k-1$ sites by residue modulo $q$, breaking ties by exponent. Record the ordered residues together with their signs. This gives the pattern at $q$.

Fix any constant $A\ge2$. There exist positive constants $\epsilon,K,\lambda$ with $\epsilon<1<K$ such that the following holds. Set

~~~math
 u=\epsilon w,\qquad v=K w,\qquad
 \mathcal Q_k=\{q\in r\mathbb Z:\lambda k/H\le q\le 2\lambda k/H\},
 \qquad \rho_k=\lfloor\lambda k/\ln k\rfloor .
~~~

These intervals are nonempty for small enough $w$. There is a family $\mathcal F$ of returns whose least weight tends to infinity, with the following properties.

1. For every member of weight $k$, at all but an $e^{-k}$ fraction of the strides $q\in\mathcal Q_k$, its pattern in $\mathcal F$ contains at least $A^k$ **disjoint systems**, each of $\rho_k+1$ independent rows. Disjointness here means no return belongs to two systems at that pattern.
2. Retain the nonzero sites of $C$ at probability $u$ and those of $E$ at probability $v$, independently. On the retained bits, join a binary word to another when the second sum exceeds the first by one in the prime cycle and the first word minus the second, with $+1$ at zero, is a member of $\mathcal F$. In the bipartite graph on two copies of the words, the expected maximum matching size divided by the number of words per side is at least $0.9$.

To specify the rows, put the marked site first, followed by the ordered sites above. For the exponent $e_i$ at each coordinate write $e_i=a_i+q n_i$ with $0\le a_i<q$. The row for signs $\sigma_i$ is

~~~math
                      (\sigma_i(\beta^q)^{n_i})_{i=1}^k .
~~~

Independence is over $\mathbb C$ within a system. The first entry is one. Each return contributes only one row at each stride. The other returns in a system need not occur on the same random mask.

## Matching before deletions

By (5) of the [marked bit estimate](one-marked-bit-and-any-second-residue-class.md#the-information-in-the-marked-bit),

~~~math
 T(u,0)\le C'\epsilon,\qquad
 1-T(u,v)\le \sqrt{(C' e^{-cK}+o(1))/\epsilon}.
~~~

First fix $\epsilon$ small and then $K$ large so $T(u,v)-T(u,0)>0.96$ eventually.

For any fixed mask, the largest matching using all primitive moves of sum one has size $\sum_y\min(h_y,h_{y+1})$ with the counts of (1) there. Indeed between each two successive nonempty fibers the [primitive coupling](../2026-12-13/primitive-switches-preserve-the-binary-fiber-marginals.md#transport-between-two-endpoint-fibers) has uniform marginals and changes only a primitive signed representation of one. This gives Hall's condition on the smaller side. A representation with no zero subsum becomes a primitive zero sum on negating it and adjoining the marked term, since any zero subsum containing that term would leave a complementary zero subsum. The successive matchings use disjoint vertices on each side.

Moves avoiding $E$ preserve its entire subword. By fixing this subword and summing over its values, their share of the matching, normalized by the number of all words per side, is at most the matching fraction on $C$ alone. Removing those edges therefore still leaves expected normalized size above $0.96$. All remaining moves give returns in our starting family.

## How much a deletion costs

For a given return $P$ of weight $k$, let $b,c$ count its nonzero sites on $C,E$, respectively, so $b+c=k-1$. On any mask containing the necessary sites, a fraction $2^{1-k}$ of starting words can realize this directed move. Each specified sign forces the corresponding bit. Thus deleting all edges of this type costs at most

~~~math
              m(P)=(u/2)^b(v/2)^c                                   \tag{1}
~~~

in expected matching fraction. Costs add for an upper bound, whether or not the moves are disjoint.

For each fixed $k$ the number of possible anchored primitive returns is bounded in terms of $k$ alone. Indeed reorder the nonzero sites and transfer the equation to the unit. The $k-1$ powers belong as a tuple to $\langle\beta\rangle^{k-1}$ of rank $k-1$. For each fixed sign list they solve a linear equation with right side one and no vanishing subsum. Use the [uniform unit-equation bound of Evertse, Schlickewei and Schmidt](https://annals.math.princeton.edu/2002/155-3/p04). The exponents are determined because $\beta$ is nontorsion. Thus the total cost for each fixed $k$ tends uniformly to zero. We can remove all weights below some $k_0(w)\to\infty$ at total cost $o(1)$ by a diagonal choice.

## Patterns of small rank

Fix a remaining $k$ and $q\in\mathcal Q_k$. We will use $\lambda\le1/4$. We have

~~~math
 \ln M(\beta^q)=qH\ge\lambda k>
             \tfrac12(\rho_k+1)\ln(\rho_k+1)
~~~

for all sufficiently large $k$. In any pattern every subfamily of evaluated rank at most $\rho_k$ has cardinality at most

~~~math
          C_0^{\rho_k}\rho_k!
               \le \exp((\lambda+o(1))k)
~~~

by the [rank bound (4)](counting-the-shapes-of-primitive-signed-returns.md#residues-and-rank). The orientation and the marked exponent zero eliminate common signs and translations. The canonical ordering eliminates extra rows from permuting ties.

Call a pattern deficient in a current family if it contains fewer than $\lceil A^k\rceil$ disjoint independent systems of size $\rho_k+1$. Greedily remove independent systems of that size within the pattern until the rest has rank at most $\rho_k$. Therefore a deficient pattern contains at most

~~~math
      (\rho_k+1)\lceil A^k\rceil+C_0^{\rho_k}\rho_k!
                             \le (2A)^k                               \tag{2}
~~~

returns for large enough $k$. This bound still applies after arbitrary earlier deletions.

## Repeated deletion

There are at most $2q/r$ possible residues for the nonzero sites, since $r$ divides $q$. For a fixed $q$ the number of patterns is bounded by

~~~math
                2^{k-1}\binom{2q/r+k-2}{k-1}.
~~~

The binomial counts multisets and the power of two allows every ordered sign list. By (1)–(2), the total cost of the members of all patterns at the moments when they **first** become deficient is at most

~~~math
       (2A)^k\binom{2q/r+k-2}{k-1}(K w)^{k-1}\le e^{-4k}.             \tag{3}
~~~

Indeed $q/r\le 2\lambda k/(rH)$ and $w/(rH)=R/H\to1$. By the binomial bound the left side is at most $(2A)^k(C_3 K(\lambda+w))^{k-1}$ with $C_3$ absolute. Fix $\lambda$ sufficiently small depending only on $A,K$, then take $w$ small. Each pattern at this stride enters the count only once. Its size decreases thereafter.

For this weight delete any return whose pattern is currently deficient on more than an $e^{-k}$ fraction of $\mathcal Q_k$, and repeat until no deletion is possible. For each deleted return, a fraction greater than $e^{-k}$ of the strides have already counted it in (3), including patterns deficient before any deletion. Average (3) over the strides. This bounds the total cost deleted at weight $k$ by $e^{-3k}$, independently of the number of strides.

Summing over $k\ge k_0(w)$ costs $o(1)$. The remaining finite family has property 1 by termination and property 2 by the matching estimate. In particular it is nonempty.

## A consequence at small weight relative to the rate

When $k$ is large enough that $e^k>|\mathcal Q_k|$, every stride in the interval must work for that return. This holds for $k\ge 2\ln(1/w)$ for small $w$, since $|\mathcal Q_k|\ll k/w$. Also one can require any one prescribed stride in each interval to work for all surviving returns, even at smaller weights. Give that stride half the sampling mass and use the uniform law for the other half in the deletion argument, with threshold $e^{-k}/2$. The extra factor two in the cost is harmless.

The statement gives a sufficient target for proving uniform growth. It would suffice to rule out such families at stride $r=2$ and offset $a=1$ on the strict record trials for one fixed $A$. The rank bound used here controls deficient patterns. It leaves open whether a large matching can live entirely on the patterns that survive.
