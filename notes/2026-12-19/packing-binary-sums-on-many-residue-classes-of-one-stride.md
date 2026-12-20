# Packing binary sums on many residue classes of one stride

Choose whole progressions of positions, with all the choices repeated in every block of length $q$. We prove near-full binary growth on a typical selection of $m$ progressions for

~~~math
                 m\ln(2+qR)=o(qR).
~~~

For a power of two $q$ the range improves to $m=o(qR)$ as $qR\to\infty$, with expected fractional loss $O(m/(qR))$. For such eligible strides with $qR$ sufficiently large one can also choose at least $c qR$ progressions in succession from arbitrary lists of half the residues, retaining $0.99$ bits per position even after arbitrary deletions. The packing may depend on the retained positions.

Here $R$ is the log count per digit of the **ordinary** binary sums. The conclusion holds even for packing translates of that entire set, and the selection argument works at composite strides too.

The main argument is finite. We give each rational relation a leading position using only divisibility by two. If a fixed set of progressions often admits a new leading position, a few translates of that set cover one another by leading positions. This forces the full relation lattice on their union to have small determinant. Its image on even one progression rules this out.

## The finite statement

Use the [inputs and lengths of the single progression estimate](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#the-finite-experiment). In detail, let $p$ be an $n$-bit prime and $x$ have order at least $n$ in the multiplicative group. Put

~~~math
 A_j=\left\{\sum_{0\le i\lt j} w_i x^i:w_i\in\{0,1\}\right\},
 \qquad A=A_n,\quad R=\frac{\ln|A|}{n},\quad D=\lfloor n^{1/3}\rfloor .
~~~

Suppose $\ln|A_D|\le D(\ln2)/128$. Let $d_D(v)$ be the least degree through $D$ of a monic integer polynomial vanishing at $v$ modulo $p$, with constant coefficient $\pm1$ and coefficient maximum at most $2^{2D}$. Set it to infinity if there is no such polynomial. Require

~~~math
       1\le q\le(\ln n)^5,\qquad d_D(x^q)=d_D(x)<\infty .
~~~

Except for at most $D$ integers $b$ in

~~~math
       \left\lceil \frac{n}{2q}\right\rceil\le b\le
       \left\lfloor\frac{\ln p-\ln |A|-n^{2/5}}{qR}\right\rfloor ,
~~~

the following estimates hold simultaneously. For $E\subseteq\mathbb Z/q\mathbb Z$ take the translates

~~~math
   \sum_{a\in E}\sum_{i=0}^{b-1} w_{a,i}x^{a+qi}+(x^{qb}-2)A,
                   \qquad w_{a,i}\in\{0,1\},                         \tag{1}
~~~

using representatives from zero to $q-1$. Write $P_E$ for the maximum number of pairwise disjoint translates among them. Every translate has size $|A|$. For a uniform $m$-element set $E$, $1\le m\le q$, put

~~~math
              s=qR,\qquad
              \mathcal D(E)=1-\frac{\ln P_E}{mb\ln2}.
~~~

**Theorem.** For all sufficiently large $n$, if $s\ge 8$, then for every $1\le u\le s/2$,

~~~math
 \boxed{\displaystyle
   \mathbb E\,\mathcal D(E)
    \ \le\ C\frac{(m-1)(1+u)\ln(2+s)}s
             +\frac{\psi(2\pi\mathrm e\,e^{-2u})}{\ln2},
     \quad \psi(t)=(1+t)\ln(1+t)-t\ln t .}                           \tag{2}
~~~

Here and below $C$ is absolute. For $m=2$ the factor $\ln(2+s)$ in (2) may be deleted.

In particular as $s\to\infty$ and $m=o(s/\ln s)$, one can keep $2^{(1-o(1))mb}$ disjoint translates with probability tending to one. Take $u\to\infty$ slowly in (2) and use Markov's inequality. For any fixed $\epsilon>0$ the conclusion $P_E\ge 2^{(1-\epsilon)mb}$ holds with probability at least $1-\epsilon$ throughout $m\le c_\epsilon s/\ln(2+s)$ for $s$ sufficiently large. These bounds also hold for the number of distinct unshifted binary sums on the selected positions.

The logarithm in the general estimate depends only on $qR$, even if $q$ is arbitrarily large compared to $qR$. The mask uses just $m$ random residues, with deterministic repetition over $b$ blocks.

## The lattice problem

Write $N=qb$. By the [finite quotient and norm bounds (7)–(9)](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#a-finite-quotient-detecting-any-overlap) there is an algebraic unit $\beta$ reducing to $x$ and a finite ring

~~~math
         G=\mathbb Z[\beta]/(\beta^N-2)\mathbb Z[\beta].
~~~

Let $\Lambda$ be the kernel of $\mathbb Z^N\to G$ given by the coefficients on the consecutive powers of $\beta$ starting at one. The image on any one residue class modulo $q$ has the same size $I$, since $\beta$ is a unit. With the same exceptional lengths as in the cited bound,

~~~math
                       \sigma=\frac{\ln I}b=s+o(1).                    \tag{3}
~~~

Meeting translates in (1) must have equal readings in $G$. Indeed for the difference polynomial $W$ on the chosen positions and some signed binary polynomial $V$ of length $n$ we would have $W(x)+(x^N-2)V(x)=0$. With $d=\deg\beta<D$ and $H=\ln M(\beta)\le R$, the log absolute norm at $\beta$, if nonzero, is at most

~~~math
          d\ln(N+3n)+(N+n)H\le O(D\ln n)+\ln p-n^{2/5}<\ln p .
~~~

This forces equality at $\beta$ and proves the claim after reduction to $G$.

The lattice is preserved by the shift

~~~math
      T(v_0,\ldots,v_{N-1})=(2v_{N-1},v_0,\ldots,v_{N-2}).
~~~

The argument below uses just this inclusion $T\Lambda\subseteq\Lambda$, full rank, and the lower bound $I$ on the image size of each residue class in $\mathbb Z^N/\Lambda$.

## Subspaces of small covolume

For rational subspaces $W\subseteq\mathbb Q^N$ use Euclidean covolumes in their spans. Set

~~~math
       c(W)=\ln\det(\Lambda\cap W),\qquad c(0)=0.
~~~

Then $c(W)\ge0$ by integrality of the minors, and

~~~math
           c(W+V)+c(W\cap V)\le c(W)+c(V).                            \tag{4}
~~~

Indeed, add the two lattices, projecting the second perpendicular to the first. Quotienting the second lattice by the intersection divides its covolume by that of the intersection. The subsequent orthogonal projection can only decrease this quotient volume. Enlarging the sum lattice to the entire intersection with $W+V$ can only decrease the covolume.

For $E\subseteq\mathbb Z/q\mathbb Z$ let $L_E$ be the coordinate space on all $b|E|$ positions with residues in $E$. Take the largest subspace $U_u(E)\subseteq L_E$ maximizing

~~~math
                          u\dim W-c(W).
~~~

A maximum exists since squared covolumes are positive integers and the dimensions range over a finite list. By (4) the sum of any two maximizers is a maximizer, giving the unique largest one. For nonempty $E$ we have

~~~math
       U_u(E)=L_E\quad\Longrightarrow\quad
                 b\sigma\le c(L_E)\le u b |E|.                      \tag{5}
~~~

The first bound is the log index from just one residue class. The second compares with zero.

The following transfer works for every $0\le g<N$, including zero. When $E+g\subseteq S$ modulo $q$,

~~~math
                  T^g U_u(E)\subseteq U_{u+\ln2}(S).                  \tag{6}
~~~

For $g=0$ we may also leave $u$ unchanged. To see this, write $W=U_u(E)$. For each $V\subseteq W$ maximality gives $c(W)-c(V)\le u(\dim W-\dim V)$. The log covolume difference is the log covolume of the projected lattice in $W/V$. The map $T^g$ on Euclidean quotients has norm at most two and maps this lattice into the projected lattice for $T^g W/T^g V$ with full rank. Hence

~~~math
     c(T^g W)-c(T^g V)\le (u+\ln2)(\dim W-\dim V).
~~~

Every rational subspace of $T^g W$ occurs as $T^g V$. Take the intersection of $T^g W$ with $U_{u+\ln2}(S)$ for $T^g V$. By (4) adjoining $T^g W$ to that maximizer cannot decrease the objective, proving (6). The same argument with norm one proves the assertion at $g=0$.

## Leading positions and a covering argument

For a nonzero rational vector $v$ define its leading position by

~~~math
        \ell(v)=\mathop{\rm argmin}_{j:v_j\ne0}
                                  \big(N\nu_2(v_j)+j\big),
~~~

where $\nu_2$ counts factors of two with denominator factors subtracted. The minimum is unique since the displayed quantities are distinct modulo $N$. The factor of two at the wrap gives

~~~math
                    \ell(T^g v)=\ell(v)+g\pmod N .                    \tag{7}
~~~

Vectors with distinct leading positions are linearly independent over $\mathbb Q$. Rational scalar multiplication shifts the minimum value by a multiple of $N$. In a nontrivial linear combination the smallest such value among the nonzero summands is therefore unique. The corresponding coordinate cannot cancel since the other entries there have strictly greater valuation.

Let $J_u(E)\subseteq E$ consist of the residues modulo $q$ of all leading positions of nonzero vectors in $U_u(E)$. For a fixed nonempty set $B$ of $k$ residues define

~~~math
      Y=Y_u(B)=\{a\notin B:a\in J_u(B\cup\{a\})\},\qquad
      \alpha=|Y|/q,\qquad v=u+\ln2 .
~~~

**Covering lemma.** If the integer $t\ge2$ and $k t v<\sigma$, then

~~~math
                   kt(1-\alpha)^{t-1}\ge1 .                          \tag{8}
~~~

Indeed, choose $t$ independent uniform shifts $g_i$ in $\mathbb Z/q\mathbb Z$. The expected number of occurrences in the lists $B+g_i$ missed by all $Y+g_j$ with $j\ne i$ is exactly the left side. If this were less than one, we could arrange that every occurrence is covered. Let $S$ be the union of the shifted copies of $B$.

For each $a\in S$ we then have $a=y+g_j$ for some $y\in Y$, with $`(B\cup\{y\})+g_j\subseteq S`$. A vector leading in residue $y$ can be shifted by the $b$ different integers in $[0,N)$ representing $g_j$ modulo $q$. By (6) all resulting vectors belong to $U_v(S)$. By (7) their leading positions exhaust the class $a$. Thus the space has a vector leading at every position in $L_S$. Independence gives $U_v(S)=L_S$, contradicting (5) since $v|S|\le vkt<\sigma$.

It follows for $s\ge8$ and $1\le u\le s/2$ that

~~~math
                 \frac{|Y_u(B)|}{q}
                     \le C\frac{k(1+u)\ln(2+s)}{s}.                  \tag{9}
~~~

For $kv\le \sigma/8$ take $t=\lfloor\sigma/(2kv)\rfloor$ and use $\alpha\le\ln(kt)/(t-1)$ from (8), together with (3). Otherwise increase the absolute constant and use $\alpha\le1$. For $B$ empty there can be no leading residue at a singleton, since its $b$ shifts in the same class would give (5) at $v<\sigma$.

## Removing the logarithm for a single fixed residue

Take $`B=\{a_0\}`$, $Z=Y_u(B)-a_0$ and suppose $Z$ is nonempty. Write $r$ for the least positive number of terms of $Z$ summing to zero with repetitions allowed. The successive partial sums starting at zero and omitting the repeated endpoint give $r$ positions. Each is obtained from the preceding one by an increment in $Z$, including the return to zero. They therefore form a set $S$ covered by the same leading-position argument, with each predecessor serving as a shifted singleton. This gives $\sigma\le rv$.

For completeness, $r\le\lceil q/|Z|\rceil$ even at composite $q$. We use the elementary fact that if two finite sets $A_1,A_2$ in an abelian group contain zero and zero has just one representation in their sum, then

~~~math
                    |A_1+A_2|\ge |A_1|+|A_2|-1 .
~~~

Induct on $|A_2|$, the singleton case being immediate. Otherwise there is $e\in A_1$ with $e+A_2$ not contained in $A_1$. Indeed, invariance of $A_1$ by each translation from $A_2$ would put $-A_2$ inside $A_1$. Replace the two sets by

~~~math
            A_1\cup(e+A_2),\qquad A_2\cap(A_1-e).
~~~

They still contain zero, their sum is contained in the old sum, their sizes have the same total and the second size decreases. A new representation of zero would give $(e+b')+b=0$ with $b',b\in A_2$ and $e+b\in A_1$. Old uniqueness forces $b'=0$ and $e+b=0$, hence $e=b=0$ too. This proves the induction. Apply the fact successively to the sums of $`Z\cup\{0\}`$ up to $r-1$ times. Zero always has just the all-zero representation, so $1+(r-1)|Z|\le q$, giving the claimed bound. Consequently

~~~math
                 \alpha\le\frac{v}{\sigma-v}\ll\frac{1+u}{s}.         \tag{10}
~~~

## From leading positions to disjoint translates

Choose $E$ uniformly and mark a uniform element $a\in E$. Equivalently choose a uniform $(m-1)$-element set $B$ first, then $a$ uniformly outside it. Thus

~~~math
       \frac{\mathbb E|J_u(E)|}m
              =\mathbb E_B\frac{|Y_u(B)|}{q-m+1}.
~~~

For $m\le q/2+1$ apply (9) or (10) directly. For larger $m$ the trivial bound one suffices since $s\le q\ln2$. In all cases this gives the first term of (2), with the asserted improvement at $m=2$.

For each $E$ fix the bits in $J_u(E)$ to zero, leaving $F=E\setminus J_u(E)$. Every nonzero rank-$`j`$ sublattice of $\Lambda\cap L_F$ has covolume at least $e^{uj}$. Otherwise its span would give positive objective at threshold $u$, forcing $U_u(F)\ne0$. But $U_u(F)\subseteq U_u(E)$ by (6) at shift zero, and no leading position from that space lies in $F$.

Now set $l=b|F|$. When $l>0$, the scaled kernel $e^{-u}(\Lambda\cap L_F)$ is weakly stable, meaning that every nonzero sublattice has covolume at least one. All differences from a chosen binary word in a single reading class lie, after scaling, in the Euclidean ball of radius $e^{-u}\sqrt l$. The [Gaussian estimate and optimization for weakly stable lattices](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#the-spectral-estimate-and-the-two-digit-ranges) give at most

~~~math
                      \exp\big(l\psi(2\pi\mathrm e\,e^{-2u})\big)
~~~

words per class. Explicitly, the log count divided by $l$ is at most $`2\pi\mathrm e\, e^{-2u}y-\ln(1-e^{-y})`$ for any $y>0$, which gives this bound by minimization. The estimate uses [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19). The class size is one if $l=0$.

Keeping one word per class gives disjoint translates by the norm argument. Thus

~~~math
           \mathcal D(E)\le \frac{|J_u(E)|}m+
                     \frac{\psi(2\pi\mathrm e\,e^{-2u})}{\ln2},
~~~

proving (2) by averaging.

## Extending any prescribed collection

There is also a deterministic extension result. It handles a choice made after seeing previous progressions. Say that $B$ passes at $u$ if $U_u(B)=0$. In other words, every nonzero rank-$`j`$ sublattice of $\Lambda\cap L_B$ has covolume strictly above $e^{uj}$. A passing set remains passing on every subset. In fact **on any $l$ individual positions** from its progressions, including incomplete progressions, (1) gives at least

~~~math
                 \exp\big(l(\ln2-\psi(2\pi\mathrm e\,e^{-2u}))\big)  \tag{11}
~~~

disjoint translates when the other bits are fixed to zero. This is the same lattice estimate in that coordinate space. The translate being moved stays $(x^N-2)A$ throughout.

Fix $1\le u\le s/2$. For **every** passing $B$ of size $k\ge1$,

~~~math
 \boxed{\displaystyle
   \frac1q\left|\{a\notin B:B\cup\{a\}\text{ fails at }u\}\right|
                     \le C\frac{k(1+u)\ln(2+s)}s .}                  \tag{12}
~~~

A failure might have all its leading positions in $B$. Thus the statement requires a step beyond (9).

Let $Z$ be the set of failing extensions. For each $a\in Z$ the space $`U_u(B\cup\{a\})`$ contains a vector with nonzero projection on residue $a$, since otherwise it would be a nonzero space in $L_B$ with nonnegative objective. For any $P\subseteq Z$, the $b$ shifts of that vector by multiples of $q$ belong to $U_{u+\ln2}(B\cup P)$ when $a\in P$, by (6). Their projections on $a$ are independent by the leading-position argument applied just to the projection. The projections on $`P\setminus\{a\}`$ are zero. Thus

~~~math
                  \dim U_{u+\ln2}(B\cup P)\ge b|P|.
~~~

A rational subspace of dimension $h$ has exactly $h$ possible leading positions. Independence gives the upper bound. For the lower bound take a nonzero vector and pass to the codimension-one subspace vanishing at its leading position, then induct. It follows that at least $|P|-k$ members of $P$ are leading residues in $B\cup P$ at threshold $u+\ln2$.

If $|Z|\ge2k$, select $2k$ elements uniformly from $Z$ and mark one of them uniformly. The mark is leading with probability at least $1/2$. Conditioning first on the other $2k-1$ positions, there must be a fixed such set $P_0$ for which

~~~math
        |Y_{u+\ln2}(B\cup P_0)|\ge (|Z|-2k+1)/2.
~~~

Apply (9) with $3k-1$ positions. Its proof at the larger threshold is identical, taking $v=u+2\ln2$ in (8). The additive $2k$ is absorbed since $s\le q\ln2$, which also handles $|Z|<2k$. This proves (12).

In particular, starting at any singleton, one can extend through $c s/((1+u)\ln(2+s))$ progressions even when an adversary prescribes a list of at least $q/2$ eligible residues at each step. Choose the absolute $c$ small enough that the present set and all failing extensions together exclude fewer than $q/2$. Every singleton passes by (5)–(7) since $u+\ln2<\sigma$.

There is a simultaneous conclusion for **ordinary subset sums**. For a passing mask chosen at one good length $b$ near the upper endpoint, (11) applies to ordinary sums on its positions truncated at every earlier length. This follows by fixing the unused digits to zero and forgetting the common translate. It does not assert that the same mask passes the lattice test for each shorter quotient.

## No logarithm at powers of two

Let $D_q$ be the maximum ratio of consecutive positive divisors of $q$, so $D_q=2$ for powers of two greater than one. For $1\le k<q$ we have

~~~math
       \frac{|Y_u(B)|}q\le C\frac{D_q k(1+u)}s .                    \tag{13}
~~~

Consequently (2) and (12) hold with $\ln(2+s)$ replaced by $\min(D_q,\ln(2+s))$. For (12) we may apply (13) directly with the **entire set of failing extensions** in place of $Y_u(B)$ when $B$ passes. In fact we prove (13) with $Y_u(B)$ enlarged to the set $Z$ of all $a\notin B$ for which some vector in $`U_u(B\cup\{a\})`$ is nonzero on the class $a$.

First let $C_0$ be any coset of the subgroup of size $h$ for $h\mid q$. For every nonzero rational subspace $W\subseteq L_{C_0}$,

~~~math
             c(W)\ge(\sigma/h-\ln2)\dim W .                          \tag{14}
~~~

Indeed at threshold $w=c(W)/\dim W$ the space $U_w(C_0)$ must be nonzero, since $W$ ties zero or the maximum is strictly positive. Shifts by multiples of $q/h$ preserve the coset and act transitively on its $bh$ individual positions. Apply (6) and (7) to a single nonzero vector of $U_w(C_0)$, using exponents in $[0,N)$. We obtain $U_{w+\ln2}(C_0)=L_{C_0}$. Then (5) proves (14).

Put $\alpha=|Z|/q$. We can assume $|Z|\ge 2k$ since otherwise (13) follows from $s\le q\ln2$. Take the smallest divisor $h$ of $q$ at least $2k/\alpha$, so $h\le 2D_q k/\alpha$. Some coset $C_0$ contains at least $2k$ members of $Z$ by averaging. Take $P$ to be exactly $2k$ of them and set

~~~math
          V=U_{u+\ln2}(B\cup P),\qquad W=V\cap L_P .
~~~

The independent projections used in (12) give $\dim V\ge2kb$, using only the definition of $Z$. Killing the $kb$ coordinates of $B$ leaves $\dim W\ge kb$. Also $c(W)\le c(V)$, since the projection of $\Lambda\cap V$ onto the coordinates of $B$ is integral and has covolume at least one in its span, with kernel $\Lambda\cap W$. Therefore

~~~math
          (\sigma/h-\ln2)\dim W
             \le c(W)\le c(V)\le 3kb(u+\ln2).
~~~

This yields $\sigma\le h(3u+4\ln2)$, proving (13). The argument also bounds $|C_0\cap Z|$ by $2k-1$ in **every** coset whenever $h(3u+4\ln2)<\sigma$.

## Averaging the loss over all covolume thresholds

There is a sharper mean estimate, eliminating the free parameter $u$ in (2). Put $d_q=\min(D_q,\ln(2+s))$ and use $d_q=1$ for $m\le2$. For $E$ fixed write $H_E$ for the Shannon entropy in nats of the reading in $G$ of independent fair bits on its $mb$ positions. Then

~~~math
       \boxed{\displaystyle
        \mathbb E\,\mathcal D(E)
          \le 1-\frac{\mathbb E H_E}{mb\ln2}
          \le C\left(\frac{(m-1)d_q}{s}+(1+s)e^{-s}\right).}         \tag{15}
~~~

The first inequality follows since one can pack one translate per distinct reading. We prove the second by using the variance of the bits separately on orthogonal subspaces.

Fix $E$. Put $J=\lfloor s/2\rfloor$, $V_0=0$, $V_j=U_j(E)$ for $1\le j\le J$, and $V_{J+1}=L_E$. These spaces are nested by the proof of (6) at zero shift, since raising the threshold only improves the inequality used for inclusion. Use real spans for orthogonal projections. Let $P_j$ project onto the complement of $V_j$ inside $V_{j+1}$, of dimension $r_j$, for $0\le j\le J$. The lattice

~~~math
               \Gamma_j=P_j(\Lambda\cap V_{j+1})
~~~

has every rank-$`i`$ sublattice of covolume at least $e^{ji}$. Indeed it is a lattice by rationality of the flag. For a saturated sublattice take the preimage of its span inside $V_{j+1}$, giving a rational subspace $W$ containing $V_j$. Its projected log covolume is $c(W)-c(V_j)\ge ji$ by maximality at $j$, or by integrality at $j=0$. Passing to a smaller lattice of the same rank preserves the bound.

Let $X$ be the fair bit vector, and condition on its reading in $G$. By the entropy chain rule reveal $P_j X$ in descending order of $j$. At stage $j$ let $Z$ denote the reading and all the already revealed projections. Take $X'$ independently from the conditional law given $Z$. Then

~~~math
 \begin{aligned}
   \Delta_j &=P_j(X-X')\in\Gamma_j,
   \\ \mathbb E\|\Delta_j\|^2
      &=2\mathbb E\|P_jX-\mathbb E(P_jX\mid Z)\|^2
        \le 2\mathbb E\|P_jX-\mathbb E P_jX\|^2=r_j/2 .
 \end{aligned}
~~~

Indeed the difference has zero higher projections and belongs to the kernel. The variance uses the covariance matrix $1/4$ times the identity on $L_E$. The conditional entropy of $P_jX$ given $Z$ is unchanged on additionally giving $X'$, so it is at most the entropy of $\Delta_j$.

For a random vector on $\Gamma_j$ with this second moment bound, comparison with the probability proportional to $`\exp(-2\pi\mathrm e\,y e^{-2j}\|z\|^2)`$ bounds its entropy by

~~~math
          r_j\big(\pi\mathrm e\,y e^{-2j}-\ln(1-e^{-y})\big),
               \qquad y>0 .
~~~

This follows by nonnegativity of relative entropy and the same Gaussian estimate as above applied to $e^{-j}\Gamma_j$. Minimize over $y$ and sum the conditional entropies to get

~~~math
             mb\ln2-H_E\le
                       \sum_{j=0}^J r_j\psi(\pi\mathrm e\,e^{-2j}).
~~~

For $j<J$ we have $r_j\le b|J_{j+1}(E)|$ by the count of distinct leading positions. The marked-element proof of (2), now with (10) and (13), gives

~~~math
                   \frac{\mathbb E r_j}{mb}
                           \le C\frac{(m-1)(2+j)d_q}{s}.
~~~

The series of $`(2+j)\psi(\pi\mathrm e\,e^{-2j})`$ converges by comparison with $(2+j)^2 e^{-2j}$. The final term uses just $r_J\le mb$. This proves (15).

## At the unconditional strides

Put $Q=(\ln n/\ln\ln n)^3$. For an input satisfying the short-prefix condition, all but $O(\ln n)$ primes $q\in[Q,2Q]$ satisfy the degree condition, and $R\ge(243/4-o(1))/Q$, by the [prime stride argument](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#an-unconditional-interval-of-successful-strides). To have a growing number of selectable progressions even at this lower bound, take any $L\to\infty$ with $2LQ\le(\ln n)^5$. Again at most $O(\ln n)$ primes in $[LQ,2LQ]$ fail the degree condition. Take any of the others.

For every good $b$, (2) gives near-full binary packing with probability tending to one on a uniform set of $o(L/\ln L)$ progressions. For a fixed loss of one percent, (12) allows at least $c L/\ln L$ successive choices even from the prescribed lists above. Use $u=5$ in (11), for which $`\psi(2\pi\mathrm e\, e^{-10})<0.01\ln2`$. For example, one can take $L=(\ln n)^5/(2Q)$ here.

The distinction from [sampling individual bits](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md) is that a single random choice now determines the positions in all $b$ blocks. The disjointness in (1) additionally allows the entire ordinary word as a summand.

## Size needed for uniform growth

For every $E$, regardless of the selection rule, the [embedding box estimate](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#a-finite-quotient-detecting-any-overlap) on the whole word of length $qb$ gives

~~~math
         \ln P_E\le qb H+O(d\ln(2qb))\le b(s+o(1)).
~~~

Thus retaining $0.99$ bits per selected position requires $m\le (s+o(1))/(0.99\ln2)$. For every eligible power of two the sufficient count from (12)–(13) is at least $c s$ for large $s$, matching this order of magnitude. To infer absolute exponential growth by this route one needs a positive fraction of $q$ with a fixed positive rate per selected position. That step remains open.

## A test with a prescribed growing stride

Here is a version using only the finite binary sets, with no choice of stride or lattice in the question. At every sufficiently large $n$ fix

~~~math
              q=2^{\lfloor 5\log_2\ln n\rfloor},\qquad
              \mathcal B=\left[\left\lceil\frac n{2q}\right\rceil,
                           \left\lfloor\frac nq\right\rfloor\right]
                           \cap\mathbb Z .
~~~

Restrict to the finite inputs in the statement for this $q$. At each $b\in\mathcal B$ let $K_b$ be the greatest $m$ with the following property, allowing zero if necessary.

> In each of $m$ rounds, after seeing all previous choices, an adversary offers any set of at least $q/2$ residues modulo $q$. The chooser can pick a fresh residue from each offer, so that for **every** subset of $l$ individual positions in the chosen progressions at least $2^{0.99l}$ disjoint translates in (1) can be kept using just those positions.

The words kept may depend on the subset. The common translated set stays fixed throughout. This game is finite. Its value is bounded on both sides by the ordinary log count per digit, uniformly over the inputs.

~~~math
                 c R\le \frac{\mathop{\mathrm{median}}_{b\in\mathcal B} K_b}{q}
                          \le \frac{R+o(R)}{0.99\ln2}.               \tag{16}
~~~

Indeed $qR\to\infty$ uniformly by the lower bound at $Q$ above and $q\ge(\ln n)^5/2$. At most $D=o(|\mathcal B|)$ lengths are exceptional. At each remaining length (13) with $u=5$ proves the lower bound by extension, and the whole-word upper bound proves the other direction.

Uniform exponential growth of ordinary sums is therefore equivalent to winning at least $\eta q$ rounds for some absolute $\eta>0$ at half the lengths on **every** such input. One direction follows from (16) with a uniform lower bound on $R$. In the other direction a failure of uniform growth supplies inputs with $R\to0$ passing the two finite conditions for every stride through $(\ln n)^5$, by the [strict-decrease construction](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#proof-of-the-fixed-stride-criterion). They violate the proposed bound by (16).

Unconditionally (16) gives at least $c(\ln n)^2(\ln\ln n)^3$ rounds at half the lengths. A constant positive fraction of the prescribed stride remains the target.
