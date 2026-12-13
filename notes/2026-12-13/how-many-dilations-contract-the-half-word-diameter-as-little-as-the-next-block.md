# How many dilations contract the half-word diameter as little as the next block?

Let $m=\lceil\log_2p\rceil=2s$, let $x$ have order greater than $2m^2$ in $\mathbb F_p^\times$, and let $A=S_s(x)-S_s(x)$ be the differences of ordinary binary half-word endpoints. Write $D$ for the undirected Cayley diameter with step set $A$, $D_z$ for the diameter with step set $A+zA$, with $zA$ denoting scalar multiplication. At the genuine next block $z_0=x^s$, the step set is exactly $S_m(x)-S_m(x)$. Work along any sequence of marks with $\ln D/\ln m\to\infty$ and
```math
                         \ln D_{z_0}\ge\tfrac12\ln D.
```
These hypotheses cover the marks that could prevent a uniform power decrease in diameter. Let $P$ be the monic irreducible marked unit polynomial supplied by the full-width diameter inverse, put $d=\deg P$, let $\alpha$ be a root, and put $H=\ln M(P)$ and $K=\mathbb Q(\alpha)$. At every sufficiently large such mark the prime is unramified in the power order, and evaluation at $x$ gives a degree-one prime $\mathfrak p$ of $K$. Write $h_{\mathfrak p}(z)$ for the *least* value of $d$ times the absolute logarithmic Weil height among $Z\in K$ which are units at $\mathfrak p$ and reduce to $z$.

For every nonzero scalar simultaneously,
```math
      d\ln D_z=\ln p-sH-h_{\mathfrak p}(z)+O(d\ln m),                  \tag{1}
```
with an absolute implied constant. In particular the rank of any scalar in the ordering by diameter satisfies
```math
     \ln\#\{b\in\mathbb F_p^\times:D_b\ge D_z\}
                     = 2h_{\mathfrak p}(z)+O(d\ln m).                   \tag{2}
```
Ties are included. The special next block has $h_{\mathfrak p}(x^s)=sH$, hence its rank has logarithm $mH+O(d\ln m)$. The worst asymptotic log-diameter ratio alone measured the infimum of $H$. The rank now records the measure of the individual marked source, to absolute precision $O(d\ln m/m)$ after division by $m$. [Full-width inverse and sharp diameter criterion](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#the-exact-diameter-change-when-the-word-doubles-in-length)

On the shell $\ln D\asymp(\ln m)^4$, a sequence with $H\to0$ has
```math
  \ln\#\{b:D_b\ge D_{x^s}\}\sim \ln |S_m(x)|\sim mH .
```
Thus the uniform exponential lower bound for the ordinary binary word is equivalent to a uniform exponential lower bound on the number of dilations at least as slow as its own next block, within these hypotheses. Positive-density examples in that same shell are available for every fixed unit with sufficiently small $H>0$. All the conclusions permit nonuniform coefficient heights of the minimal polynomials.

## The native upper count and lifts of all prime scalars

The full-width inverse gives $d\ll m/\ln D$, $M(P)<2$ and $H\le(2/3+o(1))\ln2$. For the last bound use the actual $H$ in its ratio inequality and the assumed ratio of at least one half. The complete ordinary binary equality partition at $x$ agrees with the one at $\alpha$. Since $d\ln m=o(m)$, the discriminant of $P$ has modulus less than $p$: Hadamard on the Vandermonde matrix gives $|\mathrm{disc}(P)|\le d^d M(P)^{2d-2}$. Thus the order-to-maximal-order index is prime to $p$, and the stated prime $\mathfrak p$ exists.

Write $h_K(Z)=\ln NJ+\sum_\sigma\ln^+|\sigma Z|$ for the height in question, with $J=\mathcal O_K\cap Z^{-1}\mathcal O_K$ and all embeddings counted separately. The integrality at $\mathfrak p$ of $Z,Z^{-1}$ is the condition that their residues can be compared to elements of $\mathbb F_p^\times$. For each lift of $z$, all sums in $k(A+zA)$ lift to $J^{-1}$; at embedding $\sigma$ their modulus is at most $2ks\max(1,|\sigma\alpha|)^{s-1}\max(1,|\sigma Z|)$. In a fractional ideal $I$, the product of the absolute conjugates of any nonzero vector is at least $NI$. Rescaling these intervals and complex disks to unit size and packing in the maximum norm bounds occupancy by $3^d\max(1,\prod R_\sigma/NI)$, where $R_\sigma$ are the radii. Applying this with $k=D_z$ gives
```math
                  d\ln D_z\ge\ln p-sH-h_K(Z)-O(d\ln m).                 \tag{3}
```
This uses $\mathcal O_K+Z\mathcal O_K=J^{-1}$ by ideal valuations. [Ideal box and fiber bounds](../../solved-conjectures/research/lehmer-mahler-measure/the-exceptional-dilations-of-a-slow-binary-endpoint-law.md#a-collision-identifies-the-slope-at-the-same-prime)

In fact $h_{\mathfrak p}(z)\le\tfrac12\ln p+O(d\ln m)$ uniformly. The ring of integers in Minkowski space has covolume at most $|\mathrm{disc}(P)|^{1/2}$. Its box of equal radii $e^{u/d}$ has at least $e^{u-O(d\ln m)}$ elements by averaging translates of the half-sized box and taking differences. Choose $u=\tfrac12\ln p+C d\ln m$ with a sufficiently large absolute $C$ so that the number of ordered pairs exceeds $p$. Two pairs have equal $a-zb$ modulo $\mathfrak p$. Differences of their coordinates have norms less than $p$, since their log norms are at most $u+d\ln2$. Thus a nontrivial pair of differences gives a ratio of nonzero elements of $\mathfrak p$-valuation zero reducing to $z$. The ratio has $h_K$ at most $u+d\ln2$ by the denominator-ideal formula. Finiteness for bounded height (also proved below) ensures the least height exists. In particular (3) gives $\ln D_z\gg m/d\gg\ln m$ uniformly, since $sH\le(1/3+o(1))m\ln2$.

## A pencil from both short phase sequences

Failure of coverage at radius $D_z-1$ gives a nonzero frequency $b$ for which both length-$`s`$ centered integer sequences $u_j=[b x^j]_p$ and $v_j=[bz x^j]_p$ have absolute values at most $Cpm/D_z$. To see this, at each site of each half word take $m$ independent uniform digits through $\lfloor (D_z-1)/m\rfloor$. The law is supported on $(D_z-1)(A+zA)$; at a missing residue Fourier inversion gives a nontrivial coefficient of modulus at least $1/(p-1)$. Each identical single-digit factor occurs $m$ times, so the geometric series bounds every phase by $O(m/D_z)$. Pigeonhole digits through $m$ on $\lceil2m/\log_2m\rceil$ sites to find a modular relation of degree $O(m/\ln m)$ with nonzero end coefficients after trimming and clearing the content. Every shifted application to either sequence vanishes integrally by the phase bound, since $D_z$ is superpolynomial. Continue both sequences bilaterally over the rationals and let $R$ be the primitive polynomial of their least common recurrence.

Put $r=\deg R$ and choose an integer $0\le c\le r+1$ such that $w=u+cv$ has minimal recurrence $R$ and $1+cz\ne0\bmod p$. Each irreducible factor of $R$ excludes at most one value of $c$: cancellation of the highest occurring order at that factor is a linear equation in $c$. One more residue is disallowed by the second condition. The one-orbit Hankel inequality at length $s$ applied to $w$ yields bounded $M(R)$ and
```math
                 r(\ln D_z-O(\ln m))\le\ln p-s\ln M(R).                \tag{4}
```
Here $\max|w_j|\ll rpm/D_z$, the loss of $2r-1$ sites costs $O(r)$ after the initial bounded-measure estimate, and $r\ll m/\ln D_z=o(m/\ln m)$. Some irreducible factor $Q$ of $R$ vanishes at $x$ by reduction of its recurrence. It must be $P$ up to sign. Otherwise $p$ divides the nonzero resultant of $P$ and $Q$, whose log is $O((d+r)\ln m)=o(m)$: apply the discriminant product formula and the Vandermonde bound to the squarefree product of these two primitive irreducibles, including their leading coefficients in the discriminant. This contradiction also shows that every irreducible factor of $R$ distinct from $P$ is nonzero at $x$ modulo $p$. Since $\ln D_z\gg m/d$, we have $r=O(d)$ uniformly. [Rank-one determinant bound](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#one-nontrivial-character-forces-a-bounded-degree-unit)

If $P$ occurs at least twice in $R$, then $r\ge2d$ and $\ln M(R)\ge2H$. Equation (4) gives $d\ln D_z\le\tfrac12\ln p-sH+O(d\ln m)$. The uniform bound on $h_{\mathfrak p}(z)$ then gives the opposite inequality to (3). This proves (1) in the repeated-factor case.

Suppose $P$ occurs once in $R$. Let $T$ be the rational companion shift acting on length-$`r`$ columns; in particular translating a recurrent Hankel matrix by $j$ sites multiplies it on the left by $T^j$. Form the leading $r$ by $r$ Hankel matrices $U,V$ of $w,v$. The matrix $U$ is invertible by minimality. There is a rational polynomial $B$ of degree less than $r$ such that $v_j=B(\mathrm{shift})w_j$ for every $j$, since the first $r$ shifts of $w$ span the bilateral solution space. Thus $V=B(T)U$. Put $l=s-2r+1$. The integer polynomial in $Y,W$
```math
      \det\!\big((YU-V)+W(T^lYU-T^lV)\big)
          =\det U\,\det(YI-B(T))\,\det(I+WT^l)
```
has every coefficient divisible by $p^{r-1}$. Indeed all columns of the four integer matrices in its left side are multiples modulo $p$ of the same geometric column, so every mixed determinant has this divisibility. On $|Y|=|W|=1$, each column has norm at most $C r^{3/2} p m /D_z$. Dividing by $p^{r-1}$ and taking the logarithmic Mahler measure yields an upper bound $\ln p-r\ln D_z+O(r\ln m)$. On the other hand Gauss's lemma gives an integral constant times the primitive parts of the two one-variable factors. The primitive part of $\det(I+WT^l)$ has measure $M(R)^l$: reverse the variable and use the primitive resultant with $X^l-Y$. The primitive part of $\det(YI-B(T))$ contains the minimal polynomial of $B(\alpha)$ to the power $d/[\mathbb Q(B(\alpha)):\mathbb Q]$, as seen from the $d$ conjugates of $\alpha$ in the spectrum of $T$. Its log measure is therefore at least $h_K(B(\alpha))$. This proves
```math
              h_K(B(\alpha))+s\ln M(R)
                       \le \ln p-r\ln D_z+O(r\ln m).                    \tag{5}
```

It remains to identify the residue of $B(\alpha)$. Write the generating Laurent series $\sum_{j\ge0}w_j Y^{-j-1}=N_w(Y)/R(Y)$, with $\deg N_w<r$, and similarly $N_v$. The numerators are integral since they come from the first $r$ integer entries by multiplication by $R$. The leading coefficient of $R$ is bounded by $M(R)$, so the recurrence may be continued modulo $p$. In the prime field $N_w=b(1+cz)R/(Y-x)$ and $N_v=bzR/(Y-x)$. Since $P$ occurs once, $P$ is unramified modulo $p$, and all other factors of $R$ are nonzero at $x$, $R'(x)\ne0$. Also $\alpha$ is a simple pole of the generating series for $w$ and $N_w(\alpha)\ne0$. Shifting the sequence multiplies the residue at this simple pole by $\alpha$, hence $B(\alpha)=N_v(\alpha)/N_w(\alpha)$. This value has well-defined reduction $z/(1+cz)$. It follows that
```math
               Z=B(\alpha)/(1-cB(\alpha))
```
reduces to $z$, and $h_K(Z)\le h_K(B(\alpha))+d\ln(1+|c|)$ by the projective height inequality for the integral map $(a,b)\mapsto(a,b-ca)$. Combining (5) with $r=O(d)$, $r\ge d$ and $M(R)\ge M(P)$ proves the upper bound in (1).

## Counting the slopes in height order

Uniformly for $0\le h\le\tfrac12\ln p+O(d\ln m)$ one has
```math
          \ln\#\{z:h_{\mathfrak p}(z)\le h\}
                           =\min(2h,\ln p)+O(d\ln m).                  \tag{6}
```
The upper bound follows by counting native elements of height at most $h$. Their denominator ideals $J$ have norm at most $e^h$. The Dirichlet series for ideals at $1+1/m$, bounded by $\zeta(1+1/m)^d$, counts them by $e^{h+O(d\ln m)}$. For each fixed denominator, round every $\max(1,|\sigma Z|)$ upwards to a dyadic power. This costs at most $e^{O(d\ln m)}$ choices, each with product of radii at most $2^d e^h/NJ$. Packing inside $J^{-1}$ gives at most $e^{h+O(d)}$ elements for each shape.

Here is a lower bound with the same additive error. Use $u=\min(h,\tfrac12\ln p-d\ln2-1)$. In the ring of integers let $E$ be the nonzero points with $|\sigma a|\le e^{u/d}$ for all embeddings. The box and covolume estimates above give $|E|\ge e^{u-O(d\ln m)}$ when $u\gg d\ln m$, and the case of smaller $u$ is immediate from the element one. Every ratio $a/b$ of such points has height at most $u$ and gives a nonzero prime scalar. Distinct native ratios remain distinct after reduction, since the norm of any nonzero cross difference has modulus at most $2^d e^{2u}<p$.

For a fixed ratio $Z$, the permissible denominators $b$ belong to $J$ and satisfy $|\sigma b|\le e^{u/d}/\max(1,|\sigma Z|)$. Ideal packing bounds their number by $3^d e^{u-h_K(Z)}$. Grouping the ratios of height at most $u-Cd\ln m$ in intervals of length one, the upper height count just proved bounds the total number of such ordered pairs by $e^{2u-Cd\ln m+O(d\ln m)}$. For large absolute $C$ this is less than half the number of pairs in $E^2$. Every remaining ratio has multiplicity at most $e^{O(d\ln m)}$. This proves (6). Inserting the two height cutoffs $h_{\mathfrak p}(z)\pm C d\ln m$ into (1), using the scalar itself for the trivial lower bound when the lower cutoff is negative, proves (2).

Finally, two distinct $K$-lifts $Y,Z$ of the same nonzero scalar satisfy $\ln p\le h_K(Y)+h_K(Z)+d\ln2$. Indeed the ideal $(Y-Z)J_YJ_Z$ is integral and divisible by $\mathfrak p$, and the embedding bounds on its norm give the inequality. The known lift $\alpha^s$ of $x^s$ has height $sH$, and $2sH+d\ln2<\ln p$ in the present range. It is therefore the unique least-height lift. For a sequence with $H\to0$, the finite native binary support obeys $m I(H)\le\ln|S_m(x)|\le mH+O(d\ln m)$, where $I(H)/H\to1$. When $\ln D\asymp(\ln m)^4$, Dobrowolski's degree bound makes $d\ln m=o(mH)$. These estimates give the asserted comparison with the actual original binary count. Conversely the radical construction places each fixed low-measure unit on this shell with its ordinary exponent and log-diameter ratio, so the exponential rank lower bound would imply Lehmer. The uniform lower bound on this rank at the genuine next-block dilation remains open.

## A single ball of square-root cardinality replaces the prescribed dilation

Let $r_p$ be the first integer $k$ with $|kA|\ge\sqrt p$. Already for an arbitrary symmetric generating set $A$ containing zero in the prime cycle,
```math
               r_p\le\mathop{\mathrm{median}}_{z\ne0} D_z\le4r_p
                                                                            \tag{7}
```
for large $p$. The lower bound holds for every dilation because $|k(A+zA)|\le |kA|^2$. For the upper bound put $B=2r_p A$ and $N=|B|$. Then $N\ge\min(p,2\sqrt p-1)$ by Cauchy–Davenport. The mean of the additive energies of $B,zB$ over $z\ne0$ equals $N^2+N^2(N-1)^2/(p-1)$, by counting separately coincident pairs and pairs with both differences nonzero. Its excess over $N^4/p$ is at most $N^2$. If $|B+zB|\le p/2$, Cauchy–Schwarz forces excess at least $N^4/p$. Fewer than half the scalars can do this. For each remaining scalar the sum of two copies of $B+zB$ is the full field, proving (7). This is the Cartesian-square form of the finite-field projection second moment. [Finite-field projection bounds](https://www.acadsci.fi/mathematica/Vol43/vol43pp0171-0185.pdf)

In the range of (1), the median height of a nonzero scalar is $\tfrac12\ln p+O(d\ln m)$. The lower bound follows from (6) using a sufficiently large negative error in the height threshold. The upper bound holds for every scalar. Equations (1) and (7) consequently give
```math
       d\ln r_p=\tfrac12\ln p-sH+O(d\ln m),\qquad
                    \ln D_{x^s}=2\ln r_p+O(\ln m).                     \tag{8}
```
In particular the genuine next-block diameter agrees, up to factors polynomial in $m$, with the square of the diameter for a typical uniformly chosen dilation.

The near-critical hypothesis on $D_{x^s}$ can be *removed* from the resulting square-root ball criterion. Indeed suppose merely that $\ln D/\ln m\to\infty$ and $r_p\ge D^{1/4}$. Then (8) still holds. To see this, apply the one-orbit inverse to the half-word diameter $D$ alone, obtaining an irreducible marked $P$ with $d\ll m/\ln D$, $H=\ln M(P)\le 2\ln2+o(1)$, and
```math
                   d(\ln D-O(\ln m))\le\ln p-sH .
```
Each nonzero signed half-word difference $F$ not divisible by $P$ has $|\mathrm{Res}(P,F)|\le s^d e^{(s-1)H}<p$ for large $m$. Thus all ordinary half-word comparisons transfer. If $P$ has an end coefficient of modulus greater than one, divisibility would contradict the unit end coefficients of a nonzero trimmed signed difference. In that case $|S_s(x)|=2^s>\sqrt p$ and $r_p=1$. Thus $P$ is a nontorsion monic unit. Its native box bounds $p\le(CmD)^d e^{sH}$, giving
```math
                          d\ln D=\ln p-sH+O(d\ln m).
```
By (7) and its pointwise lower bound on $D_z$, we have $\ln D_z\ge\tfrac14\ln D$ for **every** dilation. This supplies the lower bound on joint diameters used in the pencil proof, independently of the size of $H$. In detail each joint $R$ has degree $o(m/\ln m)$ by (4), so the resultant comparison forces divisibility by $P$. Then $r(\ln D_z-O(\ln m))\le\ln p-sH\le d(\ln D+O(\ln m))$, proving $r=O(d)$ in (5). All other steps of (1), (2) and (6), including the least-height upper bound, apply verbatim for this $P$.

Consequently $d\ln r_p=\tfrac12\ln p-sH+O(d\ln m)$ as before. Because $\ln r_p\gg\ln m$, this also gives $2sH+d\ln2<\ln p$. The lift $\alpha^s$ of the genuine dilation again has least height $sH$, proving the second part of (8). Thus whenever either $\ln D_{x^s}\ge\tfrac12\ln D$ or $\ln r_p\ge\tfrac14\ln D$, both estimates in (8) hold. For the other marks the two separate power bounds already hold.

On each of the prescribed shells $\ln D\sim(\ln m)^2$ or $\ln D\sim(\ln m)^4$ the sharp extremum of the single ball radius is therefore
```math
          \limsup_{p,x}\frac{\ln r_p}{\ln D}
              =\frac{\ln2-H_*}{2\ln2-H_*},\qquad
                  H_*=\inf_{\alpha}\ln M(\alpha),                       \tag{9}
```
where the infimum runs over nontorsion units. The desired right side exceeds one quarter, as is seen by taking Lehmer's Salem unit. For the upper bound divide (8) by the half-word diameter formula; the main term is decreasing in $H$. The errors tend uniformly to zero relative to $\ln D$ in the ranks under consideration. Sharpness follows from the high-order radical examples on each shell for fixed units approaching $`H_*`$: their genuine ratio exceeds one half and tends to twice the displayed expression evaluated at their own $H$. Consequently a constant power saving in
```math
                  r_p\le D^{1/2-c},\qquad c>0,                          \tag{10}
```
would prove Lehmer, and Lehmer implies (10) on every such shell. The test requires only the balls and diameter of the original half-word graph. The unconditional Dobrowolski decrease on the fourth-power shell gives $\ln r_p/\ln D\le1/2-c'(\ln\ln m/\ln m)^3$ for an absolute $c'>0$. The uniform fixed saving remains open.
