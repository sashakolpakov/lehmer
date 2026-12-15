# Which sets of forbidden distances attain the smallest binary growth rate?

Let $D$ consist of $K\ge1$ distinct positive integers. Let $I_n(D)$ count the subsets of $`\{0,\ldots,n-1\}`$ with no pair at a distance in $D$. Write $\lambda^K(\lambda-1)=1$ with $\lambda>1$, put $s=1-1/\lambda$, and define
```math
 c=s(1-s)^K,\qquad \eta=s^2(1-s)^{2K-1}.
```
Make a graph on the elements of $D$ by joining $a,b$ when $|a-b|\notin D$. Let $r$ be $K$ minus its number of connected components. Then at **every** width,
```math
 \frac{\ln I_n(D)}{\ln\lambda}
 \ \ge\ n+c\min(n,\max D)+r\eta(n-\max D)_+
 \ \ge\ (1+r\eta)n.                                      \tag{1}
```
The only sets attaining the limiting rate $\ln\lambda$ are $`g\{1,\ldots,K\}`$ for positive integers $g$. Every other set pays the same strictly positive minimum penalty $\eta\ln\lambda$ per site, even when the set varies with $n$. More quantitatively, if $5r<K$, at least $K-r$ of the distances lie in $`g\{1,\ldots,K+r\}`$ for some $g$. These assertions strengthen the [optimal rate depending only on the number of distances](../2026-12-09/which-distances-must-occur-within-one-sign-of-an-ordinary-binary-return.md).

## Counting by entropy and overlapping exclusions

Give each site an independent Bernoulli mark of parameter $s$. Scan from left to right. At a site with a previously selected neighbor force zero. At every other site use its mark to decide whether to select it. If $V$ is the number of sites where the scan uses the mark, the chain rule gives output entropy $h(s)\mathbb EV$, where $h(s)=-s\ln s-(1-s)\ln(1-s)$. The expected number selected is $s\mathbb EV$. Since $s=\lambda^{-(K+1)}$, one has $h(s)=(1+Ks)\ln\lambda$.

Charge each selected site for its $K$ forward neighbors, including neighbors beyond the window. Each of the $n-V$ forced sites receives at least one charge. The excess counts every charge outside the window and all but one charge at each multiply charged site. Put $d=\max D$. The last $\min(n,d)$ sites would send a charge out of the window at distance $d$ if selected. Each is selected with probability at least $c$ by requiring a one on its own mark and zeros on the at most $K$ preceding neighbors.

Fix a spanning forest of the graph on $D$, so it has $r$ edges. At a target $t\ge d$ inside the window and forest edge $`\{a,b\}`$, the predecessors $t-a,t-b$ can both be selected. Require their marks to be one and those on their preceding neighbors zero. Neither predecessor is a neighbor of the other. Their two lists of $K$ predecessors on the integer line have $t-a-b$ in common. Restriction to the window therefore leaves at most $2K-1$ marks to set to zero. The event has probability at least $\eta$. If $t$ receives $M$ charges, the induced subforest on the charging vertices has at most $(M-1)_+$ edges. The expected excess at this target is thus at least $r\eta$, also when forest-edge events are dependent.

Consequently $(1+Ks)\mathbb EV\ge n+c\min(n,d)+r\eta(n-d)_+$. Output entropy is at most $\ln I_n(D)$, proving the first inequality. The second follows from $r\le K$ and $Ks(1-s)^{K-1}\le1$, the probability of exactly one success in $K$ Bernoulli trials.

When $r=0$ the positive differences of elements of $D$ all belong to $D$. Successively subtract the smallest element $g$ from the largest and from every other element. This gives $`D=g\{1,\ldots,K\}`$. Conversely, for this set the $g$ residue classes give independent intervals. On a single interval of length $j$ the count obeys $J_j=J_{j-1}+J_{j-K-1}$, with $J_j=1$ for $j\le0$. Induction gives $\lambda^j\le J_j\le\lambda^{j+K}$ for $j\ge0$. Multiplying over the lanes gives $I_n(D)\le\lambda^{n+Kg}$. This identifies every extremal sequence at fixed $K$. For sets $D_n$ depending on the width, one has $n^{-1}\ln I_n(D_n)\to\ln\lambda$ exactly when, eventually, $`D_n=g_n\{1,\ldots,K\}`$ with $g_n=o(n)$. Indeed (1) first forces $r=0$ eventually and then $\min(n,Kg_n)=o(n)$. The lane product gives the converse.

For each fixed $D$ the generating function $F_D(z)=\sum_{n\ge0} I_n(D)z^n$ is rational. A finite transition matrix $T$ stores the last $\max D$ bits, starting at the all-zero state, and appends each allowed bit. Thus $F_D$ is an entry sum of $(1-zT)^{-1}$. For fixed $K$, its radius equals $1/\lambda$ on the dilated initial intervals and is at most $\lambda^{-(1+\eta)}$ on their complement. This separation of radii is uniform in the largest distance. It cannot be read from a bounded number of coefficients without information about the distances. For instance, at $K=2$, take $`D=\{g,2g\}`$ and $`E=\{g,g+1\}`$ with $g>1$. Both series have $I_n=2^n$ for every $n\le g$, and their radii are separated by the bound just proved.

## Near equality forces most distances into one progression

Pick one representative from each connected component and adjoin zero to get $A$. Then $|A|=K-r+1$ and $`A-A\subseteq D\cup(-D)\cup\{0\}`$. Divide $A$ by its gcd $g$, let $m$ be the largest resulting element and reduce the scaled set modulo $m$ to $B$. Thus $|B|=K-r$. Every residue in $B-B$ has a lift in $(A-A)/g$. Each of the $|B|-1$ nonzero residues belonging to $B$ has at least two lifts, using the two endpoints $0,m$. Zero has the three lifts $-m,0,m$. It follows that
```math
 |B-B|\le |A-A|-|B|-1\le K+r.
```
If $K>5r$ this is less than $3|B|/2$. For any $x=b-b'$ in $B-B$, both $B-b$ and $B-b'$ lie in $B-B$, so $|B\cap(B+x)|>|B|/2$. Two such intersections in $B$ must meet, which makes $B-B$ closed under addition. This subgroup is all of $\mathbb Z/m\mathbb Z$ because $B$ contains zero and its elements generate the group by the gcd normalization. Thus $m\le K+r$ and all the chosen representatives lie in the claimed progression.

## Applying the bound to binary returns

For a list of weights, a signed return is a nonzero coefficient word on $`\{-1,0,1\}`$ summing to zero. Call $D$ a cover if each return has a same-sign pair at a distance in $D$. This is equivalent to injectivity of the endpoint map on the $I_n(D)$ admissible sets. The two sides of an uncovered return give a collision, and subtracting a colliding pair gives an uncovered return. It follows that (1) bounds the number $Y_n$ of ordinary endpoints of **any** covered list. It applies also if one requires the pair to lie on the sign opposite to the leading term. At a measured rate below $(1+\eta)\ln\lambda$, every $K$-element cover must be a dilated initial interval. More generally its $r$ is at most $(\ln Y_n/(n\ln\lambda)-1)/\eta$.

For a real algebraic integer $1<\alpha<2$ of degree $d_0$ with all other conjugates in the closed unit disk, put $L_n=(\alpha^n-1)/(\alpha-1)$. The ordinary endpoints of its first $n$ powers lie in $[0,L_n]$. Distinct endpoints have real separation at least $n^{-(d_0-1)}$ by the nonzero integer norm of their difference. Thus
```math
 Y_n\le 1+n^{d_0-1} L_n.
```
Whenever this upper bound is less than $\lambda^{(1+\eta)n}$, a cover of size $K$ must have the indicated progression form. In particular this holds eventually if $\alpha<\lambda^{1+\eta}$. If also $\alpha\ge\lambda$, the initial interval is a cover at every width. Indeed orient the highest term positively at site $j$. If all negative sites have gaps at least $K+1$, their total weight is strictly less than $\alpha^{j-1}/(1-\alpha^{-(K+1)})\le\alpha^j$.

At a degree-one reduction $x$ modulo a prime $p$, the complete list of native and modular returns agrees whenever $n^{d_0-1}L_n<p$. A nonzero native signed value that becomes zero modulo $p$ would have a nonzero integer norm divisible by $p$, of absolute value at most $n^{d_0-1}L_n$. For fixed $\alpha<2$ this inequality holds at every sufficiently large reduction at $n=\lceil\log_2p\rceil$. This transfers the classification to those very prime-field words.

There is a finite list of candidate progressions at each fixed source in this range. Find one native return by enumerating widths, which terminates since $1+n^{d_0-1}L_n<2^n$ eventually. Each permissible $g$ must divide a positive same-sign difference of that particular return. If covers of size $K$ occur at unbounded widths within the progression regime, one candidate recurs at unbounded widths and covers all finite returns. In the general bounded-cardinality compactness argument each fixed return imposes a condition on just finitely many distance coordinates. Along a subsequence one can fix each coordinate in turn and take the diagonal limit. If each cover has at most $K$ entries the limit does also, and every finite return remains covered.

## At the plastic number width thirteen determines every distance

Let $\rho$ be the real root of $X^3-X-1$. As $\rho^5-\rho^4=1$, the preceding geometric-tail argument shows that $`\{1,2,3,4\}`$ covers every return. It is the **unique** cover of cardinality at most four for every $n\ge13$. In the following table each side lists exponents of powers of $\rho$ with the same sum. Each row forces a cover to contain at least one of the listed distances. Every equality follows by reducing the powers modulo $X^3-X-1$.

| First side | Second side | Same-sign distances |
| --- | --- | --- |
| 3 | 0, 1 | 1 |
| 5 | 0, 4 | 4 |
| 0, 6 | 3, 5 | 2, 6 |
| 0, 9 | 5, 8 | 3, 9 |
| 0, 6, 12 | 5, 8, 11 | 3, 6, 12 |
| 5, 10 | 0, 7, 9 | 2, 5, 7, 9 |
| 0, 11 | 3, 5, 10 | 2, 5, 7, 11 |

The first four rows force $1,4$, one of $2,6$, and one of $3,9$. The last three rows eliminate the three alternatives to the initial interval. At width twelve $`\{1,2,4,9\}`$ still covers. The following exact calculation checks both that boundary and all seven identities.

```python
from itertools import combinations

powers = [(1, 0, 0)]
for i in range(12):
    a, b, c = powers[-1]
    powers.append((c, a + c, b))

def endpoint(sites):
    sites = tuple(sites)
    return tuple(sum(powers[i][j] for i in sites) for j in range(3))

rows = [
    ((3,), (0, 1), (1,)), ((5,), (0, 4), (4,)),
    ((0, 6), (3, 5), (2, 6)), ((0, 9), (5, 8), (3, 9)),
    ((0, 6, 12), (5, 8, 11), (3, 6, 12)),
    ((5, 10), (0, 7, 9), (2, 5, 7, 9)),
    ((0, 11), (3, 5, 10), (2, 5, 7, 11)),
]
for left, right, distances in rows:
    assert endpoint(left) == endpoint(right)
    assert {j-i for side in (left, right)
            for i, j in combinations(side, 2)} == set(distances)

for n, expected in [(12, (74, 74)), (13, (99, 98))]:
    words = [w for w in range(1 << n)
             if all((w & (w >> d)) == 0 for d in (1, 2, 4, 9))]
    values = {endpoint(i for i in range(n) if (w >> i) & 1) for w in words}
    assert (len(words), len(values)) == expected
```

Whether the number of distances needed to cover every return stays bounded over the general arithmetic family remains open.
