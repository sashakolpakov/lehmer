# Which ordinary collisions can repeat at consecutive odd strides?

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Let $Y$ count the ordinary subset sums of $1,x,\ldots,x^{n-1}$ and $g=(\ln Y)/n$. Fix integers $r\ge1$ and $L\ge1$. For a nonzero integer polynomial $F=\sum_i c_i T^i$ supported on $[0,L]$ write $s=\sum_i|c_i|$. Suppose the **same** relation occurs at the $r$ positive odd strides,

~~~math
                    F(x)=F(x^3)=\cdots=F(x^{2r-1})=0 .
~~~

If $s$ is even and $s\le4r$, or $s$ is odd and $s\le2r+1$, then at every eligible prime, with an absolute implied constant,

~~~math
     g\gg\min\left\{1,\frac{n}{(2r-1)L},
                           \frac{\ln\ln(4s)}{\ln(2s)}\right\}.          \tag{1}
~~~

There is also an explicit margin. Such a relation forces $Y>e^{n/55}$ whenever

~~~math
              \frac{\ln s}{12}+\frac{3(2r-1)L}{160\ln p}\le1.          \tag{2}
~~~

The number of occupied sites in the *original observed word* can be arbitrarily larger than $4r$. Indeed take a nonzero signed sum $W$ of at most $2r$ arithmetic intervals of sites, all with the same positive step $h$. An interval contributes $\pm(T^a+T^{a+h}+\cdots+T^{a+(k-1)h})$, for any positive length $k$. The intervals can overlap. If $W$ vanishes at all the odd strides, apply the theorem to $F=(1-T^h)W$. Its coefficient sum is zero and its cost is even and at most $4r$. Take $L$ to be the span of its endpoints after removing a monomial. For example, one common collision of two ordinary masks of at most two runs each, at strides one and three, certifies $Y>e^{n/55}$ if their boundary sites lie in an interval of span at most $8n$ for $n\ge256$. Here $s\le8$ and $(3\ln8)/36+(9\cdot8n)/(160\ln p)<1$ since $\ln p/n>11/16$.

## Odd power sums and complementary elementary symmetric functions

Let $\alpha$ be a nontorsion algebraic number with a field automorphism $\sigma$ carrying $\alpha$ to $\alpha^{-1}$. Make a list $u_1,\ldots,u_s$ by including $|c_i|$ copies of $\operatorname{sgn}(c_i)\alpha^i$ at every occupied site $i$. Its $j$th power sum for odd $j$ is $F(\alpha^j)$. No two members sum to zero. Indeed this would require either opposite signs at the same site, or a nonzero power of $\alpha$ equal to $\pm1$.

Suppose all $r$ native readings vanish. Write $e_j$ for the elementary symmetric functions of the list, $e_0=1$. Newton's identities give $e_j=0$ at every odd $j\le\min(s,2r-1)$. In the identity for $j e_j$, a term involving an odd power sum vanishes, and a term involving an even power sum uses a smaller odd elementary symmetric function. Since $\sigma(u_i)=u_i^{-1}$, products on complementary subsets give $e_{s-j}=e_s\sigma(e_j)$. If $s$ is even and $s\le4r$, these two sets of zero coefficients cover every odd index below $s$. Thus $\prod_i(Z-u_i)$ is even, requiring its nonzero roots to occur in opposite pairs. This is impossible.

If $s$ is odd and $s\le2r-1$, the first vanishing assertion already includes $e_s$, which is nonzero. At $s=2r+1$ the two assertions cover all indices from $1$ through $s-1$. Thus every $u_i^s$ has the same value. Two different occupied sites would give a nonzero power of $\alpha$ equal to $\pm1$. A single occupied site cannot yield a zero reading. This proves the native exclusion at the odd endpoint as well.

## Transferring the zeroes at the observed multiplier

At sufficiently small $g$ the ordinary all-prime inverse supplies a nontorsion reciprocal unit $\alpha$ marking $x$, of degree $d\ll ng/\ln(1/g)$ and log Mahler measure $H\ll g$. Reciprocity gives the automorphism in the proof. For $g\le1/55$ and $n\ge256$ one has the explicit $d\le(\ln p)/12$, $H<3/160$; the slow hypothesis is impossible for smaller $n$. [Variable-rate inverse](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Explicit inverse at the original width](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

At a positive odd stride $j$, if $F(\alpha^j)\ne0$, its nonzero integral norm is divisible by $p$. The log absolute norm is at most $d\ln s+jLH$. Thus if $d\ln s+(2r-1)LH<\ln p$, all the readings lift to the same $\alpha$, which was just excluded. Condition (2) proves the explicit assertion. With the variable-rate inverse we obtain $1\ll g\ln(2s)/\ln(1/g)+(2r-1)Lg/n$. If the first term is bounded below, monotonicity of $u/\ln(1/u)$ for $0<u<1$ gives $g\gg\ln\ln(4s)/\ln(2s)$. The second term gives the other alternative in (1). Bounded $n$ can be included by reducing the absolute constant, since $Y\ge2$.

## Exact decoding for interval masks and the first possible overlap

In the range where (2) holds with $s=4r$ and $Y\le e^{n/55}$, all masks consisting of at most $r$ ordinary runs, with boundaries in $[0,L]$, have distinct $r$-tuples of odd readings. For example all $\binom{L+1}{2r}$ masks of exactly $r$ runs are distinguished. The difference of any two masks is precisely the signed interval test above. This gives exact decoding using the additional odd readings. At the single ordinary reading the known estimate bounds the mean number of ambiguities among growing-run masks. [One-reading interval collision estimate](collision-entropy-of-a-growing-number-of-disjoint-interval-sums.md)

For ordinary equal-cardinality subsets of $[0,L]$, any two different subsets in a fiber of the odd readings must have symmetric difference at least $4r+2$ in the same slow range. Therefore all subsets of size at most $2r$ within any one fixed-cardinality layer are distinguished. In the layer of size $2r+1$ every pair sharing a reading vector must be disjoint. More generally for size $2r+t$, $t\ge1$, intersections have size at most $t-1$. The fiber size is at most $\binom{L+1}{t}/\binom{2r+t}{t}$, since no $t$-subset is shared by two members. This uses only the odd strides and does not require any conjugate to be positive real. The consecutive-stride sunflower theorem uses a pencil of polynomials for its different set of readings. [Consecutive power readings](when-restricted-power-sum-fibers-must-form-sunflowers.md)

There is also a direct finite-field version. Suppose $p>4r$ and the sites in the support of $F$ give pairwise distinct powers up to sign at $x$. For an even-cost $F$ with $s\le4r$ it is impossible that all readings $F(x^{\pm j})$ vanish at the odd $j\le2r-1$. Indeed Newton's identities at $x$ kill the first odd coefficients, and applying them to the list of inverses kills their complementary coefficients. The resulting even polynomial again needs opposite roots. Thus the forward and backward readings distinguish the same even distances unconditionally in any window with powers distinct up to sign. If $F(T)$ is reciprocal or antireciprocal up to a monomial, the forward readings alone suffice in this direct version. What remains open is whether every eligible multiplier has a collision of the kind certifying (1) at parameters giving an absolute positive exponent, or already has that growth for another reason.
