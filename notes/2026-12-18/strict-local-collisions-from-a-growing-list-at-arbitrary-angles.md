# Strict local collisions from a growing list at arbitrary angles

Let $x$ be nonzero at an odd prime $p$, and consider signed returns

~~~math
      v\in\{0,1,-1\}^N,\qquad \sum_{j=0}^{N-1}v_j x^j=0
                                    \quad\text{in }\mathbb F_p .
~~~

Write $|v|$ for the number of occupied sites. Let $a\to0$, $M=aN$ and suppose a nontorsion algebraic unit $\alpha$ has log Mahler measure $H\sim a$. Assume

~~~math
   Y=\ln(1/H),\qquad M/Y^2\to\infty,\qquad
   \#\left\{\sum_j v_j\alpha^j:v\text{ returning}\right\}\le e^{o(M)} .
                                                                    \tag{1}
~~~

The last assumption holds with one reading for exact lifts. See also the [projection argument for modular returns](a-strict-local-collision-bound-from-one-large-conjugate.md) at the first crossing.

Set $R=\lfloor(\ln Y)^{1/3}\rfloor$. Take the largest $R$ values of $-\ln|\beta|$ among contracting conjugates $\beta$ of $\alpha$, or all if there are fewer. Denote their sum by $h_0$. Suppose $h_0/a\ge\theta-o(1)$ for a constant $0<\theta\le1$. One can instead use the expanding list with log moduli by reversing the sites and inverting the unit. This rescales the readings by a common scalar.

## A partition chosen before the word

There is a partition into $o(M)$ nonempty sets $J$, allowed to be nonconsecutive. Put $t_J=a|J|$. Let $W_{\mathbf k}$ be the sum of $(a/2)^{|v|}$ over returns with exactly $k_J$ occupied sites in each $J$. Write $\varphi(b)=b(1-\ln b)$ for $b>0$ and $\varphi(0)=0$. Uniformly for all profiles of total weight at most $2M$,

~~~math
 \boxed{\displaystyle
 \ln W_{\mathbf k}\le
     \sum_J t_J\varphi(k_J/t_J)
       -\frac{h_0}{a}\sum_{J:k_J\ge t_J/R}t_J+o(M).}                 \tag{2}
~~~

We use $\ln 0=-\infty$. The partition depends on the list and the scales, independently of the counts. The sum of the rates enters (2) even if every individual rate is $o(a)$. No angular separation or restriction on quotients of conjugates is needed.

For applications suppose also that $Z=\sum_{v\text{ returning}}(a/2)^{|v|}=e^{o(M)}$. Fix $0<u<1$ with $\varphi(u)<\theta$. Choose $\lfloor(1+u)t_J\rfloor$ sites uniformly in each $J$, independently between sets. The mean probability $Q$ that two independent fair binary sums on the chosen sites agree satisfies, for some $c>0$,

~~~math
       \ln Q\le -M\left(u+(1+u)\ln\frac{2}{1+u}+c\right).           \tag{3}
~~~

Indeed, if $\sum_J |k_J-ut_J|=o(M)$, the excluded sets in (2) have total $t_J$ equal to $o(M)$. Concavity bounds the first sum by $M\varphi(u)+o(M)$. Thus these profiles have exponentially small mass. Any failure of a strict saving would give a sequence of sharp exponents and hence such a profile of mass $e^{-o(M)}$ by the [positive collision transform](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#the-test). The corresponding intermediate Fourier estimate is strict as well.

When $\theta=1$ we will also prove that in every decomposition of a typical critical return, one primitive part accounts for nearly all occupied sites locally, in the aggregate sense of (9) below.

## Getting a grid for the angles

At ties choose conjugate pairs together whenever possible, taking at most one member without its mate. Make the list conjugation invariant by dropping that unpaired conjugate if necessary, at cost at most $H/R$. Drop rates below $H/R^2$, also at cost at most $H/R$. Write $r\le R$ for the remaining length and $h=h_0-o(a)$ for the remaining mass. Write the arguments in turns as $-\vartheta_i$. We use the [successive minima argument](the-sparse-pressure-from-a-growing-list-of-conjugates.md#a-power-with-controlled-arguments) with a larger lower cutoff.

In dimension $d=r+1$ take the lattice of $(jH,j\vartheta+p')$ for integer $j$ and $p'\in\mathbb Z^r$. Write $\mu_i$ for its Euclidean successive minima and $E_i=\max(0,\ln(1/\mu_i))$, with $E_{d+1}=0$. Pigeonholing the first $1+\lfloor e^{Y/d}\rfloor^r$ multiples of the angles modulo one in equal cubes of side $1/\lfloor e^{Y/d}\rfloor$ gives $E_1\ge Y/d-O(\ln d)$. Some $l$ satisfies

~~~math
                     E_l\ge\sqrt Y+R^{10}E_{l+1}.
~~~

Otherwise iteration gives $E_1\le d R^{10d}\sqrt Y=Y^{1/2+o(1)}$. Let $U$ be spanned by $l$ independent vectors of length at most $e^{-E_l}$ and let $c_0$ be the length of the projection of the first coordinate vector onto $U$. The lattice points in the unit cube $[-1,1]^d$ occupy at most $`L=(C_0\sqrt d\,e^{E_{l+1}})^d`$ translates of $U$ for an absolute $C_0$. Indeed differences between translates have norm at least $e^{-E_{l+1}}$, so use a subdivision of smaller diameter. Each translate covers first coordinates in an interval of length at most $`2\sqrt d\,c_0`$. All multiples of $H$ in $[0,1]$ occur, whence $`1\le L(2\sqrt d\,c_0+H)`$. Since $E_l\le Y$, we have $\ln L=o(Y)$, and

~~~math
               \ln(1/c_0)\ll d(\ln d+E_{l+1}).
~~~

Rescale the projection in $U$ to have first coordinate $b=e^{-E_l/2}$, so its norm is $b/c_0$. Round its coefficients in the short basis to integers, at error at most $d e^{-E_l}=o(b)$. This gives an integer $m>0$ with $mH\sim b$ and integers $q_i$ with $|m\vartheta_i-q_i|\le2b/c_0$. In particular the conjugates can be written

~~~math
  \beta_i=\exp(-2\pi\mathrm i q_i/m)\exp(-(a_i+\mathrm i w_i)h/r),
 \quad R^{-2}\le a_i,\quad \sum_i a_i=r,\quad |w_i|\ll_\theta r/c_0 .
~~~

The nearest grid residues and errors respect conjugation. Put $\Delta=mh/r$. The bounds just proved give

~~~math
   Y'=\ln(1/\Delta)=E_l/2+O_\theta(1+\ln R),\qquad
   Y'\ge\sqrt Y/3,\qquad R^3\ln(2+\max_i|w_i|)=o(Y').                \tag{4}
~~~

In particular we have kept all $r$ distinct conjugates, including different conjugates assigned to the same residue.

## Approximating halfspaces from inside

For any finite nonempty indexed family of points in $\mathbb R^r$ and $0<\eta<1/2$, there is a partition of its indices into at most

~~~math
                   \exp(O(d^2\ln(d/\eta))),\qquad d=r+1,              \tag{5}
~~~

classes such that **every** strict affine halfspace contains a union of classes missing at most an $\eta$ fraction of the whole family from that halfspace.

Here are details. Adjoin a final coordinate one to each point and use linear tests of strict positivity with parameter in $[-1,1]^d$, by rescaling. The number of sign patterns on $s$ points, allowing zero signs, is at most $(C_1(s+1))^{O(d)}$. Choose at most $d$ independent equality constraints defining the equality space, then count the open regions of the remaining hyperplanes in that space. There are at most $\sum_{i=0}^d\binom{s}{i}$ regions by induction, since each new hyperplane splits at most as many regions as it meets in its induced arrangement.

Choose $s=\lceil(C_2d/\eta)^4\rceil$ sample indices hitting every symmetric difference of two positive sets of relative size at least $\gamma=\eta/(2d+2)$, with $C_2$ a sufficiently large absolute constant. For existence take two independent uniform samples with replacement of size $s$. If the first misses such a difference, choose one it misses. With conditional probability at least $1/2$ the second has at least $\gamma s/2$ hits by the binomial variance bound. But given the pooled sample, a random split avoids any fixed such trace in the first half with probability at most $2^{-\gamma s/2}$. There are only $(C_3(s+1))^{O(d)}$ traces, by the sign bound applied twice. The product is less than $1/2$, proving existence.

Cut the parameter cube by the sample hyperplanes. There are at most $(s+2d)^d$ vertices altogether. Partition the original indices by the signs of their tests at all these vertices. The same sign bound, now in the point variable, gives (5).

Express any parameter as a convex combination with positive coefficients of at most $d+1$ vertices of the closure of its relative face. This follows by removing affine dependencies from a vertex representation. Keep indices nonnegative at all these vertices and positive at one or more. This is a union of classes contained in the positive set. Each omitted positive index is negative at some chosen vertex. Perturb each vertex a sufficiently small distance towards the parameter to enter its relative face while preserving all strict signs on the finite family. The perturbed tests agree with the parameter on the sample. Their positive sets thus differ from its positive set on less than a $\gamma$ fraction each. The omitted fraction is at most $(d+1)\gamma$, proving the claim.

## The sites and the partition

Use the [grid coordinates](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#coordinates-and-poisson-points) with $C=R^2$. Each residue has total rate at most $r\le C$, and $a_i\ge1/C$. In fixed real coordinates of dimension $r$ the contribution of a signed site at time $s=jh/r$ in channel $b=j\bmod m$ is $\pm A^{-1}e^{-sA}u_b$. Thus all the readings in (1) give at most $e^{o(M)}$ joint target vectors. The cited coordinate calculation gives

~~~math
  \|u_b\|=1,\quad \frac r m\sum_b u_bu_b^*=B=\frac{A+A^*}{2},\quad
  0\preceq B\preceq CI,\quad \mathrm{tr}\,B=r,
  \quad\|e^{-sA}\|\le1,\quad \|e^{sA}\|\le e^{Cs}\quad(s\ge0).
~~~

Also $`\|A\|\le\max_i|w_i|+O(C^3)`$, $`\|A^{-1}\|\le O((1+C)^6)`$, and $`\|e^{-sA}\|\le e^{-s/(2C)}`$ for $s$ above a fixed multiple of $(1+C)^6$.

Set

~~~math
 D_0=\frac{Y'}{10(C+1)},\quad K=\left\lfloor\sqrt{\frac{CD_0}{\ln D_0}}\right\rfloor,
 \quad T=\Delta\lceil D_0/(K\Delta)\rceil,\quad D=KT .
~~~

Use full time blocks of length $D$, divided into $K$ chunks of length $T$. Cells of length $\Delta$ align with these divisions and contain one site per channel. By (4),

~~~math
 D\sim D_0,\quad T\ge Y^{1/5},\quad CT=o(D),\quad rD=o(M),
 \quad\ln(2+\|A\|)=o(D),\quad \Delta e^{CD}\le e^{-5D}.
~~~

For each chunk starting at $s_0$, attach to site $j$ the vector

~~~math
                 x_j=e^{-(s_{\rm cell}-s_0)A}u_b,
~~~

where $s_{\rm cell}$ is the left endpoint of its cell. Apply (5) in that chunk with $\eta=1/(4R^2)$. Use the resulting classes as sets $J$, and include all sites after the last full block in one extra set if there are any. The number of classes per chunk is at most $\exp(O(R^2\ln R))=Y^{o(1)}=o(T)$. The total number is therefore $o(M)$. This completes all choices of the partition.

## Counts in the active classes

Call a class in a full block active if $1/R\le k_J/t_J\le R$. The classes above this range have total $t_J$ at most $2M/R$, and the last incomplete block costs $O_\theta(rD)=o(M)$. Freeze the signed words on all inactive classes and on the remainder. Their total weight before imposing the return condition is at most

~~~math
                 \exp\left(\sum_{\rm frozen}t_J\varphi(k_J/t_J)\right)
~~~

by the elementary binomial bound. On active sites use independent Poisson counts of mean $k_J/|J|$, with independent fair signs. Counts in this process always count events with multiplicity, including events of opposite signs that cancel. A specified signed word of the prescribed counts with no repeated site has probability equal to its critical weight times

~~~math
                    \exp\left(-\sum_{\rm active}t_J\varphi(k_J/t_J)\right).
~~~

This identity is why the profile cost in (2) has no conditioning error. For each fixed joint target after subtracting the frozen contribution, we claim that the probability of exact active counts and of hitting the target is at most

~~~math
          \exp\left(-h\sum_{\rm active}|J|+o(M)\right).               \tag{6}
~~~

Fix the original data of earlier full blocks. In one block let $L$ denote its number of active sites. Use times relative to the block start. Each block under the count condition has at most $Ra rD/h=O_\theta(RrD)$ events. Multiply the residual equation by the exponential of $A$ times the absolute end time of the current block. Contributions from all later blocks have norm at most $D^{O(1)}$, by the count bound, the inverse bound and the decay estimate summed at $0,D,2D,\ldots$. Thus the current sum with operator $f(s)=A^{-1}e^{(D-s)A}$ lies in a ball of polynomial radius with center determined by the target and earlier data.

Independently move each active event to a uniform time in its own cell. The new processes on the channels have intensity $k_J/(|J|\Delta)$ on the corresponding active cells and zero on inactive ones, with fair signs. Here each cell and channel identify a unique site. The intensities are bounded by $O_\theta(Rr/m)$. The movement changes the current sum by at most $O_\theta(RrD)\Delta e^{CD}=o(1)$. As in [the polynomial approximation (7)](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#the-box-containing-one-block), truncate the exponential to obtain an operator polynomial $p$ of degree $d_p$ with

~~~math
 \ln(d_p+1)=o(D),\qquad
 \sup_{[0,D]}\big(\|p-f\|+\|p'-f'\|\big)\le e^{-4D}.
~~~

The sum with $p$ still lies in the specified ball after increasing its radius by two. These implications hold for every choice of the new times. We next prove a bound of $\exp(-hL+o(rD))$ for the local count and ball conditions, uniformly in the center.

## Why the counts force volume

Put $\epsilon=e^{-20(C+1)T}$. Scan the events in order of their new times. Form the directions $v_b(s)=-e^{-(D-s)A}p'(s)u_b$, within $e^{-4D}$ of $u_b$. At time $s$ let $P_s$ project onto the span of the earlier selected directions transported from time $s_j$ by $e^{(s-s_j)A}$. Select a new event if the distance of $v_b(s)$ from this span exceeds $\epsilon$. At most $r$ are selected. The [transported volume identity](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#selecting-times-and-measuring-their-volume) gives the lower bound

~~~math
   \epsilon^k e^G,\qquad G=\int_0^D\mathrm{tr}(BP_s)\,ds,             \tag{7}
~~~

for the volume of the $k$ derivative columns at the selected times. Indeed transported log volume has derivative $\mathrm{tr}(BP_s)$ between selections, and each selection multiplies volume by more than $\epsilon$.

For a chunk let $V$ be the span of all directions selected up to its end, transported to its start $s_0$, backwards for those within the chunk. An unselected event at a site $j$ in this chunk satisfies

~~~math
                         \mathrm{dist}(x_j,V)\le3\epsilon .
~~~

In fact its channel vector is within $2\epsilon$ of the current span. Transport back to $s_0$ by a contraction and change its time to the left cell endpoint, at further error at most $`\Delta\|A\|=o(\epsilon)`$.

Choose an orthonormal basis of $V^\perp$. Sites violating at least one strip $|\langle v,x_j\rangle|\le3\epsilon$ for these basis vectors $v$ form a union of at most $2r$ strict halfspaces on the site vectors. By (5) this union contains a union of whole partition classes missing at most $2r\eta$ times the number of sites in the chunk. All events on the contained classes are selected. On each contained active class the count is at least $a|J|/R$. Since the total selected count per block is at most $r$, the number of active sites outside the strips in the block, multiplied by $h$, is at most

~~~math
                        2r\eta\,rD+(h/a)Rr=o(rD).
~~~

For every time $s$ in a cell, all its channels from sites inside the strips satisfy

~~~math
       \mathrm{dist}\big(u_b,e^{(s-s_0)A}V\big)
         \le e^{CT}(3\sqrt r\,\epsilon+\Delta\|A\|)=o(1).
~~~

The moving space contains the range of $P_s$ with excess dimension at most the number $k_{\rm chunk}$ of selections in this chunk. If $l(s)$ counts the active sites inside the strips in the cell at $s$, the frame identity for $B$ and its norm bound therefore give

~~~math
                (1-o(1))\frac r m l(s)
                  \le \mathrm{tr}(BP_s)+C k_{\rm chunk}.
~~~

Integrate, using $\Delta r/m=h$ and $\sum k_{\rm chunk}\le r$. Since $CrT=o(rD)$, this proves

~~~math
                             G\ge hL-o(rD).                            \tag{8}
~~~

Thus even a span chosen from the events themselves pays for almost all the active sites. This is the point of choosing the partition to work for every halfspace simultaneously.

## Integrating and returning to coefficients

By (7), (8) and $k\ln(1/\epsilon)=o(rD)$, the selected derivative volume is at least $\exp(hL-o(rD))$. Retain only this volume condition and the ball condition, allowing any list of $k\le r$ events to serve as the selected list. Bound the probability by the expected number of such unordered lists. As in [the integration over selected times](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#integrating-the-selected-times), this uses the $k$-fold product of the intensity measure divided by $k!$, with an independent original process for the remaining events. It follows directly by expanding the Poisson probabilities and choosing the $k$ indices.

Fix the remaining process and the signs and channels of the list. Some $k$ rows of its derivative matrix give a minor of magnitude at least $\binom{r}{k}^{-1/2}\exp(hL-o(rD))$ by Cauchy–Binet. For each choice of rows the polynomial map of the $k$ times into these coordinates has at most $(d_p+1)^k$ nonsingular preimages of any value, by the polynomial perturbation argument in the same reference. The projected ball has volume at most $D^{O(k)}$. The change of variables formula with multiplicity bounds the Lebesgue volume of admissible tuples by $\exp(-hL+o(rD))$, including the union over at most $2^r$ minors. For $k=0$ the volume condition itself requires $hL\le o(rD)$. Summing the intensity bounds over channels and signs costs at most $(O_\theta(Rr))^k$. This and the sum over $k$ are $\exp(o(rD))$. Thus the asserted local probability bound follows without conditioning on any choice of span.

For a global hit, these ball and count conditions must hold in every block. Each condition uses only the earlier original data and the current block with its new times. The probability bounds multiply by successive conditioning, since the current process before testing is independent of the earlier data. The sum of the error terms is $o(M)$, proving (6). Sum over the targets in (1), restore the frozen contributions, and replace $h$ by $h_0$ at cost $o(M)$. This proves (2).

## Primitive parts when the list carries the full mass

Suppose $h_0/a\to1$, $Z=e^{o(M)}$, and a family of returns of one weight $k\sim M$ has critical mass at least $e^{-o(M)}$. A primitive part is a nonempty vanishing subsum with no proper nonempty vanishing subsum. For any fixed $\delta>0$, apart from an exponentially small fraction of this family, **every** decomposition into disjoint primitive parts satisfies

~~~math
           \sum_J\left(|v\cap J|-\max_P|P\cap J|\right)\le\delta M .    \tag{9}
~~~

Here intersections count occupied sites and the maximum runs over the parts of the decomposition.

To see this, define $d(b)=\min(b,|b-1|)$ for $b\ge0$. For any fixed $\rho>0$, profiles with

~~~math
                         \sum_J t_J d(k_J/t_J)\ge\rho M
~~~

have exponentially small total critical mass among returns of weight at most $2M$. Indeed the classes with $k_J/t_J<1/R$ contribute at most $M/R$ to this distance and at most $M\varphi(1/R)=o(M)$ to (2). On the other classes (2) charges the deficit $1-\varphi(b)\ge(b-1)^2/(2(1+b))$, by integrating the second derivative $1/b$ of the deficit. Cauchy–Schwarz and $\sum_J(t_J+k_J)\le3M$ give a fixed positive loss times $M$. There are only $e^{o(M)}$ profiles by stars and bars.

The critical mass of all possible complementary returns is $Z$. Thus even allowing **any** vanishing subsum of a member of the family to have this large distance costs an exponentially small fraction of the family. The pair of the subsum and its complement determines the word, and their weights multiply. For every remaining word write $l_J=|v\cap J|$. Applying the distance bound to the full word gives $\sum_J|l_J-t_J|\le 2\rho M+o(M)$, since the sum of the positive excesses is at most $\rho M$ and $k\sim M$. Consequently every vanishing subsum with counts $K_J$ satisfies

~~~math
             \sum_J\min(K_J,l_J-K_J)\le3\rho M+o(M).
~~~

In a fixed decomposition take each part independently with probability $1/2$. The chosen union is always a vanishing subsum. In a class with $l_J>0$, put $b_P=|P\cap J|$. Then

~~~math
 \mathbb E\min(K_J,l_J-K_J)
 \ \ge\ \frac{\mathbb E[K_J(l_J-K_J)]}{l_J}
 =\frac{l_J^2-\sum_P b_P^2}{4l_J}
 \ \ge\ \frac{l_J-\max_P b_P}{4}.
~~~

Sum and choose $\rho<\delta/12$. This proves (9) simultaneously for every decomposition of each remaining word.

Different classes may still be dominated by different parts. Also, the largest $R$ rates need not carry a positive fraction of the mass under the general hypotheses of the exponential subset-sum problem. The argument does not establish uniform exponential growth.
