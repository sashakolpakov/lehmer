# Counting exterior roots from the conjugates of complex conjugation

Let $P$ be a monic irreducible reciprocal integer polynomial of degree $d=2r$, with nontorsion roots and no root-of-unity quotient between distinct roots. Let $s$ be the number of roots of modulus greater than one. Let $B$ be the number of conjugates of complex conjugation in the Galois group of its splitting field. Fix a Mahler measure ceiling $T>1$.

For every fixed integer $k\ge1$ and $0<\epsilon<1$, uniformly among these polynomials with $M(P)\le T$ at all sufficiently large degrees,
```math
              s\le k \quad\Longleftrightarrow\quad B\le d^{k+1-\epsilon}.
              \tag{1}
```
In fact $s\le k$ gives $B\le r^k$ in every degree. For $k=1$, the entire range $B\le d^{2-\epsilon}$ eventually consists of Salem polynomials and their reflections, and they have $B=r$ exactly.

There is a uniform estimate across a growing number of exponents. For all sufficiently large $d$ with $M(P)\le T$,
```math
    \ln B\le\frac{(\ln d)^2}{(\ln\ln d)^2}
    \quad\Longrightarrow\quad
     0\le s-\frac{\ln B}{\ln r}
            \ll_T\frac1{\ln\ln d}.                                  \tag{2}
```
Thus in this range rounding *up* the single observable $\log_r B$ gives exactly the number of exterior roots. The error is uniform even when that number tends to infinity.

## Counting the involutions

Label the $r$ inverse pairs of roots. At a real pair complex conjugation fixes both entries. At a unit-circle pair it exchanges them. Its remaining action exchanges two inverse pairs at a time, since each nonreal root off the unit circle belongs to a quartet. Write $u$ for the number of real pairs and $v$ for the number of exchanged pairs of labels (quartets), so $s=u+2v$. The action on the roots is faithful. A conjugate of complex conjugation is determined by the $u$ pointwise-fixed labels, the matching on $2v$ further labels, and one of two actions over each matching edge. The remaining labels must be reversed. With $(r)_s=r(r-1)\cdots(r-s+1)$ this gives
```math
                   B\le\frac{(r)_s}{u!v!}\le r^s.                      \tag{3}
```
If $s=1$, transitivity gives all $r$ possibilities. The unique exterior root is real and after reflection can be taken positive.

Use the bounded-measure block theorem for the permutation group on the inverse pairs. At sufficiently large $d$ it preserves a partition into blocks of size $b$, contains an independent alternating group on each block, and $b\gg_T d/(\ln(3d))^{212}$. Also $u\ll_T\sqrt{d\ln(3d)}$. These are the two arithmetic inputs. The group on the labels is a quotient of the group on the roots, so every permutation used to conjugate an involution below admits a lift. [Block theorem and bound on the real roots](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md)

If the involution exchanges blocks, conjugation by the alternating permutations supported on one exchanged block gives at least $b!/2$ distinct images. Indeed the induced bijection to the other block changes for every different permutation. Both ceilings for $B$ in (1) and (2) exclude this at large $d$.

Now let every block be preserved and write $u_i,v_i$ for its two counts. Each alternating group is transitive on subsets of every given size. The orbit of the set of real pairs thus gives
```math
                  B\ge\prod_i {b\choose u_i}
                        \ge(b/u)^u\qquad(u>0).
```
The matchings on the labels in each block give a second lower bound. For $v_i>0$ the alternating group has the same orbit of matchings as the symmetric group, since swapping the endpoints of one edge is an odd element of the stabilizer. Split the block into two fixed parts of sizes $\lfloor b/2\rfloor,\lceil b/2\rceil$. Fix $v_i$ points in the first and inject them into the second. The resulting number of matchings is at least $(b/(2\mathrm e))^{v_i}$, since the geometric mean of an initial segment of the descending factors of $n!$ is at least $(n!)^{1/n}\ge n/\mathrm e$. Independence between blocks yields $B\ge(b/(2\mathrm e))^v$. As $\ln(b/u)\ge(1/2-o(1))\ln d$ when $u>0$, together these estimates give $s\ll \ln B/\ln d$ uniformly for block-preserving conjugation.

When $s<b$, retain just the subset of labels on which the action differs from reversing a pair. It is the union of the real labels and the matched labels, a set of size $s$ with $s_i=u_i+2v_i$ points in each block. It can be moved independently to every subset with these block sizes. Hence
```math
                 (b/s)^s\le\prod_i{b\choose s_i}\le B\le r^s.          \tag{4}
```
For (1), $B\le d^{k+1-\epsilon}$ first gives $s=O_k(1)$ by the two lower bounds. Equation (4) then gives $B\ge d^{s-o(1)}$, which excludes every $s\ge k+1$. Equation (3) gives the converse. For (2) we first get $s=O(\ln d/(\ln\ln d)^2)$. Taking logs in (4), the loss from $s\ln r$ is at most $s\ln(rs/b)=O_T(s\ln\ln d)$. Dividing by $\ln r$ proves (2).

## A positive subset-sum rate on the excluded intervals

At a prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $Y_a(x)$ count the ordinary binary sums of $1,x,\ldots,x^{a-1}$ for $\mathop{\rm ord}_p(x)\ge n$. If all words differ then $Y_a(x)=2^a$. Otherwise take a marked irreducible unit factor of a nonzero signed collision. At this width its root $\alpha$ has exactly the same partition of the binary words as $x$, by the integer resultant bound. Normalize by taking the product of the conjugates in a root-of-unity quotient class. The minimal polynomial $P$ of this product has the same Mahler measure, and its distinct roots have no torsion quotients. Use $d,r,B$ of this normalized polynomial. In the following test require it to be reciprocal of degree at least four. [Signed collisions at the original prime](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint) · [Class products and measure](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Fix $0<\eta<1/2$. There is a single $c_\eta>0$ such that at all sufficiently large primes,
```math
       \ln B\le\frac{(\ln d)^2}{(\ln\ln d)^2},\qquad
       \operatorname{dist}(\log_r B,\mathbb Z)\ge\eta
         \quad\Longrightarrow\quad Y_a(x)\ge\exp(c_\eta a).            \tag{5}
```
Indeed (2) excludes this conjunction for $M(P)\le6/5$ above a fixed degree. Below that degree there are only finitely many normalized integer polynomials of measure at most $6/5$, all with measure greater than one. Taking the minimum with $6/5$ gives a positive logarithmic gap for all sources in the stated intervals. The native binary growth inequality gives $\log Y_a(\alpha)\ge c a\min(\ln2,\ln M(\alpha))$ at every width, using submultiplicativity to pass from its limiting exponent to the finite width. Transferring back proves (5). The same argument gives one positive rate for the whole range $r<B\le d^{2-\epsilon}$, because the only bounded-measure signature retained by (1) there would have $B=r$. [Native binary growth inequality, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1)

In particular, if sources defeat every positive exponent, their normalized degrees tend to infinity. On any subsequence satisfying the ceiling in (2), $\log_r B$ approaches its next integer from below or equals it. Small-measure Salem polynomials are exactly on the first integer, and the argument gives no uniform measure gap for them. The count of sources on the integer bands and beyond that ceiling remains unrestricted by (5).

## The weighted partition count at higher powers of the logarithm

Let $C_N$ count squarefree cyclotomic products of degree $N$. At threshold $6/5$ consider the degree-$N$ squarefree monic unit polynomials passing the Gram test, weighted by the square of the number of nontorsion root classes modulo torsion. For an integer $k\ge1$ let $W^{(k)}(N;B)$ restrict this sum as follows. For each noncyclotomic irreducible factor, require its ordinary splitting field to have at most $B$ conjugates of complex conjugation, and its **class-product polynomial** to have at least $k$ exterior roots. For every fixed $k$ and $\delta>0$,
```math
          W^{(k)}(N;B)\le C_N\exp\!\left(O_{k,\delta}
                       (B^{1/(2k)+\delta})\right)\qquad(B\ge2).
                                                                  \tag{6}
```
In particular for every fixed $A>0$ and every integer $k>A/2$, this whole contribution at $B=(\ln N)^A$ is $o(\sqrt N\,C_N)$. The restriction on the number of exterior roots applies to every noncyclotomic factor of a product. Products containing a factor with fewer exterior roots are outside this estimate.

To prove (6), write $n$ for the degree of one class-product polynomial. Its measure is less than $6/5$ and it is reciprocal by the nonreciprocal measure bound. Its splitting field is a subfield of that of the ordinary factor, so the size of its conjugacy class is at most $B$. For every fixed $j\ge2$ and arbitrarily small $\tau>0$, (1) with $k=j-1$ shows that $s\ge j$ implies $n\ll_{j,\tau}B^{1/(j-\tau)}$. For $j=1$, the same inequality follows from the one-exterior case $B=n/2$ and the bound for $j=2$.

Split the candidates at $s=2k$. For $k\le s\le2k$, the count of squarefree polynomials with boundedly many exterior roots up to degree $n$ is at most $\exp(O_k(\sqrt{n\ln(2n)}))$. For $s\ge2k+1$, use the general bounded-measure count $\exp(O(n/\ln(2n)))$ with $j=2k+1$. In both ranges, for any fixed $\delta>0$, taking $\tau$ small bounds the logarithm of the catalogue size by $O_{k,\delta}(B^{1/(2k)+\delta/2})$. The ordinary factors above each class-product polynomial require only polynomially many additional choices in $B$. Each passing product contains $O((\ln(2B))^3)$ factors, its squared weight is polynomial in $B$, and at each complementary degree the cyclotomic padding count is $O(C_N)$. The remaining powers of $\ln(2B)$ fit inside $B^{\delta/2}$. This proves (6), including bounded $B$ by adjustment of the constant. [Catalogue, torsion lifts, and padding bounds](when-the-conjugates-of-complex-conjugation-detect-a-salem-unit.md#counting-the-possible-polynomials)

For example at the cap $(\ln N)^3$ all products whose noncyclotomic factors have at least two exterior roots after taking class products give a negligible contribution. Thus at this cap any contribution on the reference scale requires a factor whose class product is Salem up to sign (or a reciprocal quadratic with one exterior root, which the measure threshold excludes). At the cap $(\ln N)^5$ at least one factor must have at most two exterior roots for a nonnegligible aggregate. No degree cutoff for the unrestricted count follows from these estimates.
