# How many sparse primitive edits one colliding pair needs in every window

Let $p$ be odd and let $y\in\mathbb F_p^\times$ have order at least $n$, where $n\le C\ln p$. Take two independent fair length-$n$ words $B,B'$, put $T=\{i:B_i\ne B'_i\}$, and condition on their ordinary endpoint collision $\mathcal A$. Write $E=-\ln\Pr(\mathcal A)$. For original sites $I$ put $J=I\cap T$ and $m=|J|$. Let $N_s$ count the $s$-element subsets $P$ of $J$ on which the signed difference $(B_i-B'_i)_{i\in P}$ sums to zero with the original power weights and has no nonempty proper zero subsum. Each of these edits swaps the two words on $P$ while preserving both ordinary endpoints. Edits chosen in disjoint windows can be applied simultaneously.

Suppose $E=o(n)$, and put $b=\lceil E+6\ln(2n)\rceil$. With conditional probability tending to one the following holds simultaneously in every arithmetic progression $I$ in the original word of length $w$ with $w/b\to\infty$, in particular every such chronological interval. Some single integer $s$ satisfies
\[
 c_C\left(\frac{\ln(w/b)}{\ln\ln(w/b)}\right)^{1/4}<s\le 16b,\qquad
      N_s \ \ge\ c w\left(\frac{c w}{b}\right)^{s-1}.                 \tag{1}
\]
Here and below absolute constants may be decreased. The candidates count actual edits of this same collision on the specified sites. Relative to the span $w$, the edit sizes in (1) are $o(w)$. The same assertion holds for one of the two collision-conditioned words alone, counting supports in $I$ with its own signs $2B_i-1$. The binary rank of available edits and the number of unions of edits were bounded earlier. The estimate here concerns individual primitives of one arity on the observed words. [Binary rank on short masks](how-many-independent-primitive-returns-one-fair-binary-word-can-flip.md) · [Numbers of unions in a collision](which-parts-of-a-fair-prime-collision-must-have-large-arity.md)

## An estimate on a single prescribed fiber

On a binary cube use the uniform measure $\mu$. Independently toggle each bit with probability $0\le\theta\le1/2$ to define the transition operator $K_\theta$. For an endpoint fiber $F$ define $k_F(x)=(K_\theta 1_F)(x)$. For any $a>0$,
\[
                \mu\{x\in F:k_F(x)<a\}\le a.                          \tag{2}
\]
Indeed the eigenvalues on Walsh characters of size $j$ are $(1-2\theta)^j\ge0$, with the constant character of eigenvalue one. For the set $D$ inside the braces this gives $\mu(D)^2\le\langle1_D,K_\theta1_D\rangle\le\langle1_D,K_\theta1_F\rangle\le a\mu(D)$. This estimate costs no factor depending on how many endpoints there are.

Before conditioning on the collision, expose $T$ and the bits of $B$ outside $J$. Conditional on $T$, the bits of $B$ are independent and fair. The collision now prescribes one particular fiber of the sum of the remaining bits: the difference is $2B_i-1$ on $T$, and $2$ is invertible. This fiber may be empty. By (2), even if $\theta$ is chosen using $T$, the probability of both the collision and a value $k_F(B)<e^{-b}$ is at most $e^{-b}$. Conditioning on the collision raises this bound to $e^{E-b}$. For edits of $B$ alone in $I$, first reveal all of $B'$ and $B$ outside $I$. Again the collision prescribes one fiber on independent fair remaining bits. For an ordinary fair word without the conditioning, (2) summed over its possible endpoints gives the same conclusion with $b=\lceil\ln |S_n(y)|+6\ln(2n)\rceil$.

If $m\ge16b$, choose $\theta=4b/m\le1/4$ and $v=\theta/(1-\theta)\le6b/m$. The probability that the random toggling set has size greater than $16b$ is at most $(e/4)^{16b}<e^{-6b}$. On $k_F(B)\ge e^{-b}$ the sum of $v^{|U|}$ over admissible zero subsums $U\subseteq J$ of size at most $16b$, including the empty one, is at least
\[
   (1-\theta)^{-m}(e^{-b}-e^{-6b}) \ \ge\ e^{2b}\qquad(b\ge1).
\]
Every such $U$ decomposes into disjoint primitive subsets of its signed support. The product over all available primitives of size at most $16b$ of $1+v^{|P|}$ counts at least one choice for each $U$. Taking logarithms gives
\[
                    \sum_{s\le16b} N_s v^s\ \ge\ 2b.                  \tag{3}
\]

The prime-field prescribed-sum bound gives $N_s\le m\exp(A_C s^5\ln(2s))$ for $s\ge2$, by fixing any one marked site of a primitive and its sign. Also $N_1=0$. Put $R=m/b$, and take $s_0=\lfloor c_C(\ln R/\ln\ln R)^{1/4}\rfloor$. For sufficiently small $c_C$ and $R\to\infty$ the contribution to (3) through $s_0$ is $o(b)$: for $2\le s\le s_0$, one has $e^{A_Cs^5\ln(2s)}v^{s-1}\le R^{-(s-1)/3}$. If every larger size through $16b$ satisfied $N_s<m(R/12)^{s-1}$, these sizes would contribute at most $mv\sum_{s>s_0}2^{1-s}=o(b)$ as well. This proves the claimed degree of growth at some arity. [Prime-field completion bound, (1) and (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md)

There are at most $n^3$ choices of $I$. Their total conditional failure probability in (3) is at most $n^3 e^{E-b}$. Before conditioning, $|T\cap I|$ is binomial of parameters $w,1/2$, hence $\Pr(|T\cap I|<w/3)\le e^{-w/18}$. After the union bound and conditioning, every progression of length at least $100b$ has at least one third of its sites active with probability tending to one. For all $w/b\to\infty$ this permits $m$ to be replaced by $w$ up to constants, proving (1). For one-word edits all $w$ sites are eligible.

## Many distinct repairs through a specified affected site

In fact for every fixed $0<\epsilon\le1/2$, all but at most $\epsilon m$ of the sites of $J$ have the following property on the same collision. Through each such site $i$, at some arity $s_i$ depending on $i$, there are at least
\[
       (c\epsilon m/b)^{s_i-1}
\]
different compatible primitive edits of that arity. For $m/b\to\infty$, the arity is bounded below by a positive constant times $(\ln(m/b)/\ln\ln(m/b))^{1/4}$ and above by $\lceil64b/\epsilon\rceil$. These estimates again hold simultaneously for every window, at the same failure probabilities up to absolute factors.

Take $\theta=16b/(\epsilon m)\le1/4$, $v=\theta/(1-\theta)$ and $k=\lceil4\theta m\rceil$. The binomial tail beyond $k$ is less than $e^{-6b}$ as above. On $k_F(B)\ge e^{-b}$ the truncated weight of successful toggle sets is at least $(1+v)^m e^{-b}/2$. For any $V\subseteq J$, decompose such a toggle set into primitives and record only the primitives that meet $V$. Their union determines all toggled sites in $V$. Bound the total weight of all potential remaining toggles by $(1+v)^{m-|V|}$ by allowing arbitrary sites outside $V$. Consequently
\[
 \sum_{\substack{P\cap V\ne\varnothing\\ |P|\le k}} v^{|P|}
             \ge |V|\ln(1+v)-b-\ln2.                                  \tag{4}
\]
The sum ranges over available primitives. This inequality applies to every $V$ at once, including a set chosen after seeing the collision. Let $V$ consist of the sites for which $\sum_{P\ni i,\ |P|\le k}v^{|P|-1}<1/4$. Its total weighted incidence bounds the left side of (4) above by $v|V|/4$. Since $\ln(1+v)-v/4\ge v/2$, one has $|V|\le2(b+\ln2)/v\le\epsilon m$.

For each remaining site the sum over arities through $s_0=\lfloor c_C(\ln(m/b)/\ln\ln(m/b))^{1/4}\rfloor$ tends to zero, using the prescribed-site completion bound and fixed $\epsilon$. If every larger arity up to $k$ had fewer than $(1/(2v))^{s-1}$ options through this site, their weighted sum would also be at most $\sum_{s>s_0}2^{1-s}=o(1)$. This contradicts its weighted incidence of at least $1/4$. Enlarging the prescribed family of windows by this second choice of $\theta$ costs only a factor two in its failure bound.

### All other sites of a repair can be required to come earlier

Fix the physical order of the sites. For $i\in J$ let $N^-_{s,i}$ count the available size-$s$ primitives whose **last** site is $i$. The preceding per-site conclusion holds with these earlier-only candidates as well.

For a fixed endpoint fiber on $h$ signs, reveal the bits from last to first on the binary tree of its words. A node has one or two children. At two-child nodes give each child probability $1/2$, and at a unary node give its child probability one. For a leaf $x$ with $U(x)$ unary nodes on its path this gives mass $2^{-h+U(x)}$. The leaf masses sum to one in a nonempty fiber. A retained site $i$ is at a two-child node of the path of $B$ exactly when its bit can be changed by editing earlier retained sites while keeping the endpoint fixed. Any such change decomposes into primitives, one of which ends at $i$ and has the signs of $B$.

Thin $J$ by independent retention of probability $\theta$, obtaining $J'$. Before conditioning on $\mathcal A$, expose $T$, $J'$ and the bits outside $J'$. The collision specifies one fiber on independent remaining bits. The tree identity therefore gives
\[
   \mathbb E(2^{U}\mid\mathcal A)\le e^E,\qquad
   \Pr\big\{\mathbb E_{J'}(U\mid B,B')>b/\ln2\mid\mathcal A\big\}\le e^{E-b}.
\]
The second assertion follows by Jensen and Markov. Both hold if the thinned subset is chosen inside one prescribed window, with $\theta$ depending on $T$. They also hold for one-word edits with the other word fixed.

Take $\theta=16b/(\epsilon m)\le1/4$ and $k=\lceil4\theta m+2\rceil$. Given that $i$ is retained, the probability of more than $k$ retained positions is less than $1/12$, by the binomial upper tail. For a fixed signed pair the probability that $i$ is retained at a two-child node with at most $k$ positions retained is at most $\theta\sum_{s\le k}N^-_{s,i}\theta^{s-1}$. Thus each site where this sum without the outer factor $\theta$ is less than $1/2$ contributes at least $\theta/3$ to the mean number of unary nodes. There are at most $3b/(\theta\ln2)\le\epsilon m$ such sites on the indicated typical event. On all other sites, applying the same prescribed-site completion bound through $s_0$ leaves some growing $s\le C_\epsilon b$ with $N^-_{s,i}\ge (1/(2\theta))^{s-1}$. A union over the prescribed windows costs at most $n^3 e^{E-b}$.

## Alternatives with disjoint supports away from the same site

Fix $0<\gamma\le1/2$. For all but $\gamma m$ of the affected sites in a window with $m/b\to\infty$, one can find at least $c_\gamma m/b$ primitive edits through that same site such that their other supports are pairwise disjoint and entirely earlier in the physical word. Each edit has at most $C_\gamma b$ sites. The conclusion holds on one collision, with probability tending to one, simultaneously in the original arithmetic-progression windows above. One chooses at most one of these overlapping edits at a given anchor. Choices of edits in disjoint original windows can be made independently.

To prove this, let $\eta=\gamma^2/16$, choose one affected site $i$ uniformly from $J$, and partition $J\setminus\{i\}$ uniformly into $k$ labeled sets with sizes differing by at most one. Augment each set by $i$. The choices are made from $T$ and auxiliary randomness, independently of the signs before the collision is imposed. Use $k=\lfloor c_\gamma m/b\rfloor$, with $c_\gamma$ sufficiently small that each augmented mask of size $h$ has $\theta=16b/(\eta h)\le1/4$. Conditional on the collision, failure of the mean-unary test on any one such augmented mask still has probability at most $e^{E-b}$, regardless of its randomly chosen location. Its mean averages a further independent thinning of that augmented mask. If $m$ is too small for the construction, count no test failure. Thus the conditional expectation, over the pair, of the fraction of failed masks averaged over the auxiliary choices is at most $e^{E-b}$. Since there are at most $n^3$ original windows, except on conditional probability $O_\gamma(n^3e^{E-b})$ this averaged fraction is at most $\eta$ in every window.

Fix such a pair and one window. For each labeled augmented mask the center $i$ is uniform among its $h$ members conditional on the mask itself, even with the pair now fixed. On a passing mask the mean-unary bound shows that at most $\eta h$ members lack the stated weighted incidence for earlier-only repairs. In particular at most $\eta h$ lack an earlier-only primitive of size at most $\lceil64b/\eta+2\rceil$. The expected fraction of masks failing to supply a primitive through the random center is at most $2\eta$. Hence for all but $\sqrt{2\eta}\,m$ centers there exists a partition into the indicated $k$ reservoirs of which at least $(1-\sqrt{2\eta})k$ supply a primitive through the center. Each chosen edit uses only its own reservoir in addition to the center.

For any prescribed smaller $k\ge1$ with $m/(kb)\to\infty$, the same construction on a mask of size $h\asymp m/k$ gives through the center at least $(c_\gamma m/(kb))^{s-1}$ alternatives of one arity $s$ in each successful reservoir, with $s\to\infty$ and $s\le C_\gamma b$ by the preceding section. The arity may depend on the reservoir. This covers actual differing sites and edits at one collision-conditioned word using its own signs.

There is a deterministic upper bound on this number of disjoint earlier repairs at a base lifting exactly to $\alpha$. Let $\rho>1$ be the largest modulus of a conjugate of $\alpha$. At this conjugate each petal, divided by the anchor power and with its prescribed signs, represents a complex number of modulus one. Across all petals the sum of the moduli of the available earlier powers after division is at most $\sum_{j=1}^{i}\rho^{-j}<1/(\rho-1)$. Hence the number of petals is strictly below $1/(\rho-1)$ at every site. Along any hypothetical sequence of Salem numbers $e^H\downarrow1$ this upper bound is asymptotic to $1/H$. The lower scale just proved is of order $1/H$ as well at adequately large reducing primes. Indeed for each fixed source of degree $d$, $\ln |S_n|\le nH+O_\alpha(d\ln(2n))$ by the archimedean lattice bound, so one may take widths with $b\le 2nH$. Every nonzero native signed difference has absolute norm at most $n^d e^{(n-1)H}<p$ at $n=\lfloor\log_2p\rfloor$ for sufficiently large primes reducing this source, yielding exact transfer. On the collision $m\ge n/3$ at these widths with probability tending to one as above. For each fixed source a positive density of primes split completely, and the prime divisors of the norms of $\alpha^j-1$ for $j\le(2X)^{1/3}$ cost $O_\alpha(X^{2/3}/\ln X)$ primes on a dyad $[X,2X)$. Thus high-order marks are available when taking the width limit first. [One-sided deterministic bounds and prime transfer](../../solved-conjectures/research/lehmer-mahler-measure/how-many-disjoint-sets-can-match-the-first-binary-power.md)

Using all the expanding conjugates gives a second deterministic bound, independent of the number of sites in the petals. Write $\lambda_j=\ln|\alpha_j|>0$ for their positive logarithmic radii, $r$ for their number, and $H(a)=\sum_j(\lambda_j-a)_+$. If there are $R$ disjoint earlier petals at the same anchor, let $F_l(T)$ be the corresponding signed relations, normalized in backward powers with constant coefficient one. Their nonconstant supports are disjoint. The real polynomial $F=R^{-1}\sum_l F_l$ has $F(0)=1$, all nonconstant coefficients of modulus at most $1/R$, and every $\alpha_j^{-1}$ as a zero. At radius $e^{-a}$ Jensen's formula applied at zero bounds the log mean of $|F(e^{-a}e^{it})|$ below by $H(a)$. Parseval bounds its squared mean above by $1+[R^2(e^{2a}-1)]^{-1}$. Hence
\[
 R\le\inf_{0<a<\max\lambda_j}
       \frac{1}{\sqrt{(e^{2a}-1)(e^{2H(a)}-1)}}\le \frac{\sqrt r}{H},
             \qquad H=\sum_j\lambda_j .
\]
The last inequality takes $a=H/(2r)$ and uses $H(a)\ge H/2$. This improves the dependence on the number of expanding conjugates in the house-only estimate when their logarithmic radii are comparable. For a complete regular grid of expanding conjugates $z\mu_r$ with $|z|=\rho>1$, averaging their evaluations instead gives $R\le\sum_{k\ge1}\rho^{-kr}=1/(\rho^r-1)$. In that case the grid cancels every backward power whose exponent is not divisible by $r$.

## The cost within one window

There is a second choice depending only on the observed sites, even though the words are conditioned on collision of the entire original sum. Write $E_I=-\ln c_I$ for the fair binary collision entropy on $I$ alone. For any event $G$ on the pair restricted to $I$,
\[
         \Pr(G\mid\mathcal A)\le \frac{c_{I^c}}{c_n}\Pr(G)
                                 \le e^{E_I}\Pr(G).
\]
The independent difference from $I^c$ has largest mass $c_{I^c}$ at zero by Cauchy–Schwarz. Also $c_n\ge c_I c_{I^c}$ by requiring two separate zero differences.

Given $J$, the fair endpoint mass function $\nu$ of $B$ on $J$ satisfies $\sum_x\sqrt{\nu(x)}\le\exp(H_{\rm Sh}(\nu))\le\exp(2E_I)$. These inequalities follow from the fair information-content bound at $1/2$ and $-1$ and monotonicity of Shannon entropy under independent addition. The exceptional fraction in (2), after summing over all fibers, is at most $\sum_x\min(\nu(x),e^{-b})\le e^{2E_I-b/2}$. Combining the inequalities yields, for any fixed $I$ and any $b\ge1$,
\[
 \Pr(k_F(B)<e^{-b}\mid\mathcal A)\ \le\ e^{3E_I-b/2},
 \qquad
 \Pr(m<w/3\mid\mathcal A)\ \le\ e^{E_I-w/18}.                         \tag{5}
\]
The ordered tree has the same localization. Given any fixed thinned mask $J'$, Cauchy–Schwarz applied on each endpoint fiber to its exact Kraft identity bounds $\mathbb E 2^{U/2}$ by $\sum_x\sqrt{\nu_{J'}(x)}\le e^{2E_I}$ on independent signs. The local comparison with the full collision increases this by at most $e^{E_I}$. This remains valid for a thinning selected using the local mismatch set alone, before imposing the collision. Jensen therefore gives a conditional bad-pair probability at most $e^{3E_I-b/2}$ for the mean-unary test at $b/\ln2$.

Thus the parameter $b$ in (1) can instead be $\lceil 6E_I+12\ln(2n)\rceil$, separately for each progression, whenever $w/b\to\infty$. For a prescribed family of disjoint windows of common length $w$ with $E_I\le e=o(w)$, choose $b=\lceil6e+2t\rceil$, with $t\to\infty$ and $t=o(w)$. By (5) the expected fraction failing either test is at most $e^{-t}+e^{e-w/18}$. With conditional probability tending to one, all but a vanishing fraction of these windows therefore supply (1) at this shorter scale, even for $w$ below $\ln n$. Any selection of one of their many certified edits per successful window flips disjoint sites, yielding different pairs of words at the same original endpoints. [Fair information-content bound, (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md)

## A test for a positive ordinary collision exponent

For a fixed window $I$ and $D\ge1$, suppose that on a proportion $\rho>0$ of the collisions, $m\ge m_0>0$ and $N_s\le mD^{s-1}$ for every $s\ge2$. Then
\[
                         E\ \ge\ \frac{m_0}{8D}+\ln\rho .              \tag{6}
\]
In fact choose $v=1/(4D)$ and $\theta=v/(1+v)$. The full probability of a random toggle keeping the endpoint is at most
\[
 k_F(B)\le(1+v)^{-m}\exp\!\left(m v\sum_{j\ge1}(Dv)^j\right)
         \le \exp(-mv/2).
\]
Here $\ln(1+v)\ge v-v^2/2\ge7v/8$ and the geometric sum is $1/3$. Use (2) with $a$ tending down to $\exp(-m_0/(8D))$ and condition as above. The same proof applies to one-word edits. For a choice of window made after seeing the words from a family of size $L$, the right side of (6) decreases by $\ln L$.

One can require bounded branching only at a proportion of the sites. Suppose on a fraction $\rho$ of collisions some $V\subseteq J$ with $|V|\ge m_0$ has at most $D^{s-1}$ compatible size-$s$ primitives through each of its sites for all $s\ge2$. Then (6) holds with this $m_0$. The encoding by primitives meeting $V$, now without truncation, bounds $k_F(B)$ by $(1+v)^{-|V|}\exp(|V|v/3)$ at $v=1/(4D)$. The same single-fiber argument then proves the assertion even if $V$ depends on the collision.

For an upper bound restricted to earlier-only alternatives one obtains
\[
                E\ge \frac{(\ln 2)m_0}{6D}+\ln\rho .
\]
Take the same conditional hypothesis on $\rho$ and $V$, now requiring only $N^-_{s,i}\le D^{s-1}$ for $i\in V$. Thin with $\theta=1/(4D)$. Given retention of such an $i$, the probability it is at a two-child node is at most $\sum_{s\ge2} (D\theta)^{s-1}=1/3$. Thus $\mathbb E_{J'} U\ge (2/3)\theta |V|$ for each of these signed pairs. By Jensen on these pairs, the conditional expectation of $2^U$ is at least $\rho 2^{(2/3)\theta m_0}$; the tree upper bound completes the proof.

There is an alternative using only disjointness. Let $R_i$ be the maximum number of available primitives ending at $i$ with pairwise disjoint supports after deleting $i$. For every integer $R\ge1$ let $N_{\le R}$ count the affected sites in $J$ with $R_i\le R$. Then the following is a finite bound on the **ordinary** collision event:
\[
  \mathbb E\left[2^{N_{\le R}/(4R)}\mid\mathcal A\right]\le e^E,\qquad
  \Pr(\mathcal A,\ N_{\le R}\ge m_0)\le 2^{-m_0/(4R)}.                 \tag{7}
\]
Indeed choose a uniform center from $J$, partition its other sites uniformly into $k=2R$ labeled reservoirs with sizes differing by at most one, and choose one labeled reservoir uniformly. Include the center in that reservoir. If $m=0$, take the empty mask. For positive $m$, every augmented reservoir has size $h\ge m/k$; empty reservoirs before augmentation are allowed. At each center with $R_i\le R$, at least $k-R$ of these reservoirs have a unary node at the center on the path of the signed word. Otherwise picking one earlier repair in each successful reservoir would violate the definition of $R_i$. Given the chosen reservoir and the signed pair, its center is uniform among its sites. Thus its total number $U$ of unary nodes has conditional mean, over these auxiliary choices, at least
\[
                 (m/k)(N_{\le R}/m)(1-R/k)=N_{\le R}/(4R).
\]
The same bound is zero for the empty mask. Kraft on the one fiber prescribed after the mask choice gives $\mathbb E(2^U\mid\mathcal A)\le e^E$. Jensen and Markov prove (7).

If $N_{\le R}\ge m_0$ on a fraction $\rho$ of ordinary collisions, (7) gives $E\ge(\ln2)m_0/(4R)+\ln\rho$. In particular a fixed $R$, $m_0\ge\delta n$ and $\rho=e^{-o(n)}$ would suffice for a positive ordinary exponent. No upper bound on the total number of primitive edits at a site is required in this test.

In particular a fixed $D$, a fixed positive fraction of original sites, and $\rho=e^{-o(n)}$ would give a positive ordinary exponent. Establishing such a uniform bound on primitive choices across the arities remains open.
