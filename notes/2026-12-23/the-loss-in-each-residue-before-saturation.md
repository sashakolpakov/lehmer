# The loss in each residue before saturation

## One lift for all alphabets

Let $p$ have $N$ bits, $P=\ln p$, and let $x$ be a nonzero residue. In $m$ positions starting at zero put

~~~math
       A=\sum_{i=0}^{m-1}\{0,x^i\},\qquad
       S_j=\ln|j A|,\qquad S=S_1,\quad s=S/m,\quad L=\ln(1/s).
~~~

Suppose the order of $x$ is at least $m$ or at least $3N$. Assume $s$ is sufficiently small. Let $J$ be the largest integer $j\ge1$ satisfying

~~~math
                      P-S_j\ge C S/L                                 \tag{1}
~~~

for a sufficiently large absolute constant $C$. Assume such an integer exists. The list terminates since $1\in A$.

**Theorem.** There is a nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$. For every $1\le j\le J$ let $`M_j`$ be the maximum, over the residues, of the number of **distinct** readings at $\alpha$ on digits $0,\ldots,j$ which reduce to that residue. Then

~~~math
 \boxed{\begin{aligned}
      \ln M_j&\ll \frac S L
                \exp\left(-c\,\frac{(P-S_j)L}{S}\right),
      \\ \ln M_j&\ll \frac S L (j/J)^2\big(1+\ln(J/j)\big),
      \\ \sum_{j=1}^J\frac{\ln M_j}{j}&\ll S/L .
 \end{aligned}}                                                       \tag{2}
~~~

The estimates still hold after any deletions of positions. They bound the difference of the two log support sizes on any subset of the words and the entropy lost on reduction under any probability law on them. In particular, if $S\le(1-\theta)P$ for fixed $`0<\theta<1`$, each residue in the binary problem has at most $\exp(O(S s^{c\theta}))$ distinct lifted readings. This works even when $m/N$ tends to infinity.

The sum in (2) costs no factor of $\ln J$. At ordinary minima the sum, divided by $S$, is itself summable over doubling lengths, even with a growing exponential weight. The cutoff there can be much closer to the full group size.

## An estimate at a single price

Write $\Lambda$ for the integer relation lattice at $x$ on $m$ sites. Use the [weighted determinant](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant)

~~~math
 \begin{aligned}
  \mathcal H(R)&=\tfrac12\inf_{0\lt w_i\le1}
     \left(\ln\det(R\,\mathrm{diag}(w_i)R^{\mathsf T})
                          +\sum_i(w_i-\ln w_i)\right),
  \\ C_a&=\min_{R\subseteq\Lambda}
             \{\mathcal H(R)+a(m-\mathrm{rank}\,R)\}.
 \end{aligned}
~~~

A basis matrix represents the lattice $R$. Suppose $`C_a<P`$ for $a\ge u=\ln\sqrt2$. Use the greatest-rank optimizer $R$ and write $r$ for its codimension. Then $r>0$ and $R$ is saturated in the ambient integer lattice. Indeed it is primitive in $\Lambda$, and the index in its integer saturation divides $p$ and is bounded by its covolume, at most $`e^{C_a}`$.

We claim that in any fixed residue the number of classes of the digit words **modulo $R$** satisfies

~~~math
          \ln\#\{\text{classes}\}\ll r(1+b)e^{-2b},
                \qquad b=a-\ln j\ge0.                               \tag{3}
~~~

To see this take weights realizing the infimum for $R$, with $`\sum_i w_i=r`$. For the application below every coordinate vector is outside the real span of $R$. Indeed otherwise saturation would put that vector in $\Lambda$, impossible. Thus every column of the orthogonal projection off the span is nonzero. Existence and the sum condition follow from [complementary minors and the Lewis weight calculation](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant).

Set $`D=\mathrm{diag}(\sqrt{w_i})`$ and let $\pi$ be projection off the span of $DR$, using column vectors for lattice elements. The projected group $\pi D\Lambda$ is a lattice since the kernel of projection on $D\Lambda$ has rank $m-r$ and the image spans $r$ dimensions. The lattice

~~~math
                            e^{-a}\pi D\Lambda
~~~

is weakly stable, meaning every sublattice has covolume at least one. Indeed adjoin lifts of a basis of any rank-$`h`$ projected sublattice to $R$. Evaluate its objective at the **same weights**. The change is the log covolume of the unscaled projected sublattice minus $ah$, and cannot be negative by optimality, since the new weights could only improve the trial.

Subtract one word in the residue from all the others. The projected, scaled differences lie in a ball of radius $j e^{-a}\sqrt r$, because the original coordinate bounds are $j$ and the weights sum to $r$. They distinguish precisely the classes modulo $R$. For any weakly stable rank-$`r`$ lattice, the [Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds the log number in that ball by

~~~math
        \frac{r e^{-2b}}{2t^2}-r\ln(1-e^{-c_0/t^2}).
~~~

Take $`t^2=c_0/(2+2b)`$ to prove (3). The weighted projection replaces the original number of sites by $r$ in the squared radius. This is needed when only a small part of the log group size remains.

## Choosing the single price

Write $`B_v(t)`$ for the ordinary Euclidean cost at width $v$ as in the [power-saving estimate (1)](a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#counts-at-one-multiplier). Since (1) holds at $j=1$, that estimate gives $`B_m(u)<P`$ when $s$ is small. We need an upper bound valid simultaneously in $j$,

~~~math
              C_{u+\ln j}\le S_j+O(S/L),\qquad
              m-\mathrm{rank}\,M\ll S/L,                              \tag{4}
~~~

where $M$ is the greatest-rank optimizer at $`B_m(u)`$.

Indeed take a consecutive equality of minimizing codimensions at $u$ with earlier width $v$ between $m/2$ and $m-1$. The argument [obtaining a recurrence](a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#obtaining-a-recurrence-even-if-the-full-lattice-minimizes) gives the fitting shifts of a monic unit polynomial $G$ of degree $D=O(S)$ at $v$. Its determinant has log at most $48S$. By [disjoint bases (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) this is at least $(D/2)\ln\lfloor v/D\rfloor$, giving $D\ll S/L$. The binary log count at $G$ through width $m$ is $O(S)$ by concatenation. The ordinary optimizer at $G$ at width $m$ has codimension at most $D$, since it contains all fitting shifts from width $v$ by nesting. The same bound holds for $M$.

Apply the [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) at $G$ with image lattice $\Lambda$. The error is $O(D+s^{1/48}S)$. Its trial lattices have codimension at most $D$, so replacing the log absolute minor sum by $\mathcal H$ and adding $u$ per missing dimension cost $O(D)$ by the [weighted comparison (4)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant). This proves (4).

More generally, suppose (4) holds with error and codimension both at most $K$, and replace (1) by $`P-S_j\ge 8K`$. Choose $`a_*\ge u`$ by

~~~math
                              C_{a_*}=P-2K .
~~~

This is possible by (4) and continuity. The objective eventually equals $P$ and every slope from $u$ on lies in $[0,K]$ because the [greatest-rank weighted optimizer](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) contains $M$. Hence for $j\le J$,

~~~math
         a_*-\ln j\ge u+(P-S_j-3K)/K,
         \qquad a_*-\ln j\ge a_*-\ln J+\ln(J/j).                     \tag{5}
~~~

Let $R$ minimize at $`a_*`$ with greatest rank. We check that the primitive gcd $F$ of its rows vanishes at $x$. It divides the gcd of $M$, which has unit endpoints by Jensen on an echelon basis and endpoint activity. We need the price-independent bound $`C_a(m)-C_a(m-1)\ll\sqrt s`$, writing the width explicitly. The [one-site proof (7)](a-submodular-formula-for-all-alphabets.md#extending-one-site-at-any-price) applies directly to the modular kernel. Indeed at threshold $1024s\le u$ the costs on widths through $m$ are at most $48S$ and strictly below $P$ by nesting and (4) at $j=1$ for the weighted cost, or by $`B_m(u)<P`$. The small codimension at width $\lfloor m/3\rfloor$ gives the equal pair used there. Its top generator still has last coordinate one up to sign, and adjoining it with weight $\sqrt{s}$ gives the same bound independently of $a$.

Now take the sum of consecutive translates of $R$. By the [shift sum proof (8)](a-submodular-formula-for-all-alphabets.md#all-shifts-of-the-gcd-at-the-original-width) after at most $K$ further translates it spans all fitting multiples of $F$ over the rationals. Each translate adds at most $O(\sqrt{s})$ to the cost by submodularity and the one-site bound. Thus the log determinant is strictly below $P$. If $F(x)\ne0$, the evaluation kernel on the fitting multiples would have index $p$, which is impossible. This argument also excludes constant $F$.

Take $\alpha$ at an irreducible factor vanishing at $x$. A cyclotomic factor would make the rows of $M$ relations at a root of unity of order at least $`\mathrm{ord}_p(x)`$. If that order is at least $m$, the [cycle bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) contradicts $\ln\det M\le48 S$ for small $s$. Otherwise use the padded ordinary optimizer at width $3N\le m$ contained in $M$. The same cycle bound and the price $u$ give cost at least $N\ln2$, contradicting $`B_m(u)<P`$.

Equality modulo $R$ implies equality at $\alpha$. Formula (3) at $`a_*`$ with (5) proves (2), taking $K$ a sufficiently large constant times $S/L$. For the sum use $`\sum_{j\le J} j(1+\ln(J/j))\ll J^2`$. The same bounds on multiplicity imply the support and entropy statements by counting preimages and bounding conditional entropy.

## A summable bound over lengths and alphabets

At $m=2^i$ choose any pair minimizing $`|A|`$ at primes of $m^3$ bits with order at least $m^3$. Write $`s_i=S/m`$, $`Z_i=2S-\ln|A+x^m A|`$. For some absolute $\eta>0$ and all sufficiently large $I$ with $`s_I`$ sufficiently small, use at each $i\ge I$ the largest $`J_i`$ satisfying

~~~math
                       P-S_{J_i}\ge s_i^\eta Z_i .
~~~

Choose one lift per pair as above and denote its maximum multiplicities by $`M_{i,j}`$. Uniformly over the minimizing pairs,

~~~math
 \boxed{\displaystyle
      \sum_{i\ge I}\frac{\exp(s_i^{-\eta})}{2^i s_i}
              \sum_{j\le J_i}\frac{\ln M_{i,j}}{j}
                         \ll s_I^\eta .}                              \tag{6}
~~~

In particular inserting any Abel weights $z^{i-I}$ for $`|z|\le1`$ into the unweighted normalized series produces an absolutely controlled error, even if we select a different mask and a different law for every term.

In fact by the [ordinary minimum estimates (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) the pair is the image of a winning algebraic reading with codimension $k$, native excess $X$ and

~~~math
          kL\ll s_i^\rho X,\qquad 0\lt X\ll Z_i
                        \le 2m(s_i-s_{i+1})
~~~

for absolute $\rho>0$. Here the binary partitions are identical through $2m$. Indeed the algebraic winner has degree at most $m$ by a collision and log measure at most $(\ln m)/2$ by the coefficient norm of a signed relation. Every nonzero difference through $2m$ has absolute norm at most $`\exp(O(m\ln m))<p`$. Thus the log count at $2m$ is at least the algebraic minimum there even though the prime sizes in the two minima differ. Its optimizer at $m$ embeds in $M$. Use this algebraic reading instead of $G$ in the common metric formula proving (4). Thus both bounds there hold with $`K=C_2 s_i^\delta Z_i`$, where $`0<\delta\le\min(\rho,1/48)`$. Take $\eta=\delta/4$. The new cutoff includes 1 and enforces $`P-S_j\ge8K`$. The construction of $R$ and $\alpha$ is unchanged. By (5), $`a_*-\ln J_i\gg s_i^{-3\eta}`$. Formula (3) and summation over $j$ now give

~~~math
         \sum_{j\le J_i}\frac{\ln M_{i,j}}{j}
                            \ll K \exp(-c s_i^{-3\eta}).
~~~

After inserting the weight in (6), the summand is at most a constant times $`s_i^{\eta-1}(s_i-s_{i+1})`$. Integrating $t^{\eta-1}$ over the disjoint rate intervals proves (6).

The estimate isolates the cost of passing to a prime cycle. It leaves open summability of the relative losses of the algebraic readings themselves.
