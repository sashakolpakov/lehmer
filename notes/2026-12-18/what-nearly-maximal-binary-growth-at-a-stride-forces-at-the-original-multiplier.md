# What nearly maximal binary growth at a stride forces at the original multiplier

For an odd prime $p$ put $n=\lceil\log_2p\rceil$ and take $x$ of multiplicative order at least $n$ modulo $p$. Write $S_w(y)$ for the subset sums of the first $w$ powers starting with one, and put
~~~math
 Y_q=|S_n(x^q)|,\quad S=\ln Y_1,\quad a=S/n,\quad L=\ln(1/a),
       \qquad \delta_q=S-\frac{\ln Y_q}{q}.
~~~
Cutting the long word into $q$ blocks gives $\delta_q\ge0$. The [ordinary binary problem](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums) is to find one fixed $q\ge2$ for which $\delta_q\ge S/q$ at every such pair.

A small deficit at one stride controls the log sizes at **every shorter width**. In fact, for $q\ge2$, $s\mid q$ and $sm\le n$,
~~~math
       asm-13\delta_q\,sm/n\le \ln|S_m(x^s)|\le asm+11\delta_q .
~~~
This estimate is entirely combinatorial. It forces large intersections of difference sets on short progressions, and it gives the following restrictions on any failure at a large stride.

* Let $k$ be the dimension of the projection in the [interleaving estimate (5)](a-brunn-minkowski-deficit-for-interleaved-binary-powers.md#a-projection-losing-little-relative-to-its-dimension). For sufficiently small $a$ and all $q\ge2$,
~~~math
                      \delta_q\ge\frac{k}{16}\min(\ln q,L).          \tag{1}
~~~
* Suppose $q$ is sufficiently large and $Y_q>Y_1^{q-1}$. There is a monic integral polynomial $Q$ of degree $D$ with $Q(0)=\pm1$ and $Q(x)=0\bmod p$. Put $H=\ln M(Q)$ and let $E(j)$ be the log volume of the first $j$ shifts of $Q$ minus $jH$. Then
~~~math
 \boxed{\displaystyle
  1-\frac1q-O\left(\frac{\ln q}{q^2}\right)
       \le\frac H a\le 1+O\left(\frac1q\right),
  \qquad DL+E(n-D)\ll \frac{S}{q}.}                             \tag{2}
~~~
Moreover $Q$ has an irreducible factor $P$ of a nontorsion unit with $P(x)=0\bmod p$ and
~~~math
                  d=\deg P\le k\le k_u(n)\le D\ll\frac{S}{qL}.                  \tag{3}
~~~
One such factor gives the comparison of all masked sums proved below. Here $k_u(n)$ is the codimension at the fixed threshold $u=\ln\sqrt2$ defined below. The measure in (2) counts **all** factors of $Q$ with multiplicity. If $a\le(2-\epsilon)h_{n-1}$ for fixed $\epsilon>0$, where $h_j$ is the least positive log measure of an algebraic unit of degree at most $j$, then $H=\ln M(P)$ for all sufficiently large $q$ depending on $\epsilon$. Indeed $D<n$ and the upper bound in (2) rules out two nontorsion factors counted with multiplicity.

## A bound for every partition

For a mask $I$ of the $n$ positions write $S(I)$ for its set of modular subset sums. Use the [projection construction and estimate (6)](a-brunn-minkowski-deficit-for-interleaved-binary-powers.md#a-projection-losing-little-relative-to-its-dimension). Write $\Lambda(w)$ for the integer kernel of evaluation at $x$ modulo $p$ on the first $w$ powers, and let
~~~math
       B_t(w)=\min_{M\subseteq\Lambda(w)}
               \big((w-\mathrm{rank}\,M)t+\ln\det M\big).
~~~
Use Euclidean covolume. Choose a greatest-rank minimizer $M_t(w)$ of codimension $k_t(w)$ and omit $w$ when it equals $n$. Put $u=\ln\sqrt2$. At the first $v\ge L/2$ with $k_v\ge10^5ne^{-2v}$ we have $k=k_v\ge1$ and $B_v\ll S$. Project off the span of $M_v$ by $\pi$. Write $Z(I)$ for the subset sums of $z_i=\pi e_i$ on $I$, and $Z$ for the full set. Then
~~~math
             |S(I)|\le |Z(I)|,\qquad \ln|Z|\le S+k/100.
~~~
The $z_i$ form a Parseval frame in their $k$-space. Each has squared length at most $384a$ by the [coordinate bound (4)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support), since $M_u\subseteq M_v$ and $B_u\le48S$.

Take any partition $I_1,\ldots,I_q$, allowing empty parts. Let $r_j$ be the rank of the steps on $I_j$ and $R$ the mean of these ranks. Put $F=\ln|Z|-\frac1q\sum_j\ln|Z(I_j)|$. In a balanced binary tree every leaf has depth at least $\lfloor\log_2q\rfloor$. Each internal node has rank at least the mean rank of its leaves. Thus the [Brunn–Minkowski estimate (4)](a-brunn-minkowski-deficit-for-interleaved-binary-powers.md#addition-with-independent-binary-steps), with weights proportional to the numbers of leaves, gives
~~~math
                  F\ge\frac{\ln2}{3}R\lfloor\log_2q\rfloor
                       \ge\frac{R\ln q}{6}.                           \tag{4}
~~~

We also charge the directions missing from each part. Project orthogonally off the span of the steps on $I_j$ inside the $k$-space. The remaining steps give a Parseval frame in dimension $t=k-r_j$. By Cauchy–Binet their squared maximal minors sum to one. Each is at most $(384a)^t$ by Hadamard. There are at least $(384a)^{-t}$ independent sets of $t$ indices.

For a finite list of real vectors the number of subset sums is at least the number of linearly independent sublists indexed by subsets, including the empty list. Induct on the list length. A zero final vector changes neither count. With a nonzero final vector $z$, each line parallel to $z$ meeting the previous support contributes at least one new point by translation of its last point in direction $z$. The number of lines is the support size after projecting the previous list off $z$. By induction this counts at least the independent sets that can be extended by $z$.

Consequently at least $(384a)^{-t}$ translates of $Z(I_j)$ occur in different fibers of the last projection. Averaging gives
~~~math
                       F\ge (k-R)(L-\ln384).
~~~
For sufficiently small $a$, this and (4) imply $F\ge(k/8)\min(\ln q,L)$ by taking three quarters of (4) and one quarter of the last estimate. Paying $k/100$ only at the root gives
~~~math
       S-\frac1q\sum_j\ln|S(I_j)|\ge\frac{k}{16}\min(\ln q,L).         \tag{5}
~~~
For the residue classes modulo $q$, the powered word can be cut into consecutive blocks of their lengths, whose supports differ from $S(I_j)$ by nonzero scalings. This proves (1). Upon failure, $a<(\ln2)/(q-1)$ since $Y_q\le p$. Hence $L\ge\ln q$ for large $q$, giving $k\ll S/(q\ln q)$. We improve this below.

## Small sums of copies of the whole support

This part works for every $q\ge2$. Put $U=S_n(x)$ and $\delta=\delta_q$. We use $mU$ for sums of $m$ members, and $m\cdot U$ for scalar dilation. Then
~~~math
        \ln|2U|\le S+4\delta,\qquad
        \ln|mU|\le S+20\lceil\log_2(m+1)\rceil\delta
                        \quad(m\ge1).                                \tag{6}
~~~
To see the first inequality, write $U=A+B$ with $A$ the largest support of one residue class modulo $q$ and $B$ the support on the remaining positions. Their two log sizes sum to at least $2(S-\delta)$ since they dominate the two largest class log sizes. By [Plünnecke and the two triangle inequalities](../2026-12-11/how-much-a-powered-binary-word-forces-at-the-original-multiplier.md#an-original-growth-estimate-at-every-sufficiently-large-prime),
~~~math
                 |2U|\le |U|\left(\frac{|U|^2}{|A||B|}\right)^2.
~~~

For the second, let $F_j=(2^j-1)U$, so $`F_0=\{0\}`$. We have $F_j=U+2\cdot U+4\cdot F_{j-2}$ for $j\ge2$ by splitting the digits at every site in binary. Ruzsa's triangle inequality with intermediate set $2\cdot U$ gives
~~~math
 \begin{aligned}
 |F_j| &\le
 \frac{|U+2\cdot U-2\cdot U|\,|2\cdot U+4\cdot F_{j-2}|}{|U|}
 \\ &\le\frac{|3U-2U|}{|U|}|F_{j-1}|
 \le e^{20\delta}|F_{j-1}|.
 \end{aligned}
~~~
The last step is Plünnecke–Ruzsa, and doubling is a bijection in the odd prime field. This proves (6).

## A bound down to stride two

There is a direct argument for every $q\ge2$, including the comparison between $x$ and $x^2$. Write $f(w)=\ln|S_w(x)|$ with $f(0)=0$. We prove
~~~math
       f(w)\le aw+C_q\delta_q\qquad(0\le w\le n),\qquad
       C_q=8+\frac{q}{\lfloor q/2\rfloor}\le11.                       \tag{6a}
~~~
In particular $C_2=10$.

Put $X=U\times x^n U$ and use the sum map $\phi$ on the two coordinates. Its image is $S_{2n}(x)$. Cutting a word of width $qn$ into $\lfloor q/2\rfloor$ such blocks and, for odd $q$, a final length-$`n`$ block, shows that
~~~math
       \ln|\phi(X)|\ge 2S-\frac{q\delta_q}{\lfloor q/2\rfloor}.
~~~
Every fiber in $X$ has size at most $\exp(C_q\delta_q)$. Indeed if $F$ is a fiber, choose one point of $X$ over each image. The translates of $F$ by these points are disjoint inside $X+X$. Thus
~~~math
                   |F|\,|\phi(X)|\le |X+X|=|2U|^2.
~~~
Apply (6).

Inside $X$ take the sums on the last $i$ sites of the first block and the first $j$ sites of the second block, for $0\le i,j\le n$. Their image is a dilation of $S_{i+j}(x)$. Hence
~~~math
                f(i)+f(j)\le f(i+j)+C_q\delta_q.
~~~
For $i+j\ge n$ also use $f(i+j)\le S+f(i+j-n)$. Consequently $g(i)=f(i)-ai$ on residues $0\le i<n$ satisfies
~~~math
          g(i)+g(j)\le g((i+j)\bmod n)+C_q\delta_q .
~~~
Average over $j$ at each fixed $i$ to get (6a).

For $s\mid q$ and $sm\le n$, (6a) bounds $\ln|S_m(x^s)|$ from above. Cutting the first $qn/s$ powers of $x^s$ into $\lfloor qn/(sm)\rfloor$ full blocks and the final remainder as below gives the lower bound $asm-(q+C_q)\delta_q sm/((q-1)n)$. The coefficient is at most $13$ for all $q\ge2$. This proves the assertion at the start of the note.

## A short common difference at every divisor of the stride

Write $\delta=\delta_q$. For every $q\ge8$, every divisor $s$ of $q$, and all $m$ with $1\le sm\le n$ one has
~~~math
       asm-2\delta\frac{sm}{n}\le \ln |S_m(x^s)|
                  \le \ln|S_{sm}(x)|\le asm+6\delta.                  \tag{7}
~~~
In particular the error on the right is independent of the width and the choice of divisor.

To prove this, let $E_0=\max_{0\le w\le n}(\ln|S_w(x)|-aw)$, with empty support list giving the one sum zero. Take $w<n$ attaining this maximum, possible since the excess vanishes at both endpoints. Extend a word of length $l\ge n$ by a length-$`n`$ word overlapping it in $w$ positions. Write $A$ for the support on the first $l-w$ positions, $B$ for the support of the new length-$`n`$ word and $C$ for the overlap support. Then
~~~math
 |S_{l+n-w}(x)|\,|S_w(x)|=|A+B|\,|C|
          \le |A+C|\,|B-C|\le |S_l(x)|\,|2U|.
~~~
Indeed $C\subseteq B$ and $B$ is centrally symmetric and a dilation of $U$. Use $r=\lfloor(q-1)n/(n-w)\rfloor$ extensions and fill the remaining $t=(q-1)n-r(n-w)$ sites with a final block of log size at most $at+E_0$. The word of width $qn$ contains the powered word at $x^q$. Thus by (6)
~~~math
        q(S-\delta)\le S+r(a(n-w)+4\delta-E_0)+at+E_0.
~~~
As $r\ge q-1$ this gives $E_0\le (4r+q)\delta/(r-1)\le6\delta$.

For the other direction the first $qn/s$ powers of $x^s$ include the powered word at $x^q$. Cut them into $b=\lfloor qn/(sm)\rfloor$ full blocks of length $m$ and a remainder of length $t'<m$. Its log size is at most $ast'+6\delta$ by the upper bound. Hence
~~~math
          b(asm-\ln|S_m(x^s)|)\le(q+6)\delta.
~~~
Since $b\ge(q-1)n/(sm)$, this proves (7).

In particular, set $A=S_m(x^s)$ where $s\mid q$, $s\ge2$, and $sm\le n$. For **every** $1\le j<s$ we have
~~~math
   \ln\big|(A-A)\cap x^j(A-A)\big|
        \ge asm-\delta(6+4sm/n).                                     \tag{8}
~~~
Indeed $A+x^j A\subseteq S_{sm}(x)$. A largest fiber of the addition map has at least $|A|^2/|S_{sm}(x)|$ pairs. Subtracting the first coordinate of a fixed pair from all the first coordinates gives distinct members of the intersection. Apply (7).

Now assume $Y_q>Y_1^{q-1}$, so $\delta<S/q$. Take $m=\lceil16n/(qs)\rceil$. For sufficiently large $q$ we have $sm\le n$ since $(q-1)\ln(n+1)\le(q-1)S< n\ln2$. Equation (8) gives at least $\exp(8S/q)$ common differences. Taking $s=q$ shows that $m\ge2$, since for $m=1$ and $j=1$ the intersection contains only zero by the order hypothesis. In particular $q^2<16n$. This part only used finite sumsets. It removes the slow-prefix assumption for the necessary direction of the [two-progression test](a-binary-stride-saving-from-two-adjacent-progressions.md) and allows a length of order $n/q^2$ at $s=q$.

## Getting a polynomial from the original binary count

Write $s_j$ for the Shannon entropy in nats of the sum of the first $j$ powers with independent fair bits, and $i_j=s_j-s_{j-1}$. For any $q\ge2$, (6a) gives $s_j\le aj+11\delta$ through width $n$. The $i_j$ are nonnegative and nonincreasing. Indeed the increment is the information about the first bit given the sum, which decreases upon adding independent noise. Thus
~~~math
 \begin{aligned}
 \sum_{j=1}^n i_j^2
   &=i_ns_n+\sum_{j\lt n}(i_j-i_{j+1})s_j
   \\ &\le a s_n+11\delta i_1\le aS+11(\ln2)\delta.
 \end{aligned}
~~~
Apply the [entropy and determinant comparison (3)](the-whole-entropy-curve-from-divisors-of-one-short-polynomial.md#a-determinant-estimate-uniform-over-the-horizon) at a sufficiently large fixed threshold. Lowering the threshold to $u$ only decreases the cost. We obtain, when $a$ is sufficiently small,
~~~math
             B_u(j)\le s_j+O(aS+\delta)
                      \le aj+O(aS+\delta)\qquad (1\le j\le n).        \tag{9}
~~~

From here on assume $q$ is sufficiently large and $\delta<S/q$. Then $a=O(1/q)$, so the error in (9) is $O(S/q)$. For every width from $\lceil n/2\rceil$ through $n$ the minimizing lattice at $u$ is nonzero, has codimension $O(S)=o(n)$, and is saturated in the full integer lattice since the cost is below $\ln p$. By the [two padding inclusions and the equal-codimension lemma](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the codimension is nonincreasing and positive. Thus at some $\lceil n/2\rceil\le w<n$ the codimensions at $w,w+1$ coincide. At $w$ the minimizing lattice consists of all integral multiples fitting in that width of a primitive integral polynomial $Q$ of degree $D=k_u(w)\ge k_u(n)$, with positive leading coefficient, nonzero constant coefficient and $Q(x)=0\bmod p$.

Write $T_Q(j)$ for the Euclidean volume of the coefficient vectors of $Q,TQ,\ldots,T^{j-1}Q$. The quantity $E(j)=\ln T_Q(j)-jH$ is nonnegative and nondecreasing, since each orthogonalized shift is a monic real multiple in the sense that the cofactor is monic, and Jensen and Parseval give norm at least $e^H$. Hence
~~~math
  wH+(u-H)D+E(w-D)=uD+\ln T_Q(w-D)=B_u(w)\le aw+O(S/q).             \tag{10}
~~~
As $D=O(S)=o(n)$ uniformly as $q\to\infty$, this first gives $H\ll a$. Both end coefficients are then units, and $H<u$ gives the upper bound for $H/a$.

For $j=\lfloor c_0D/a\rfloor$ with a small absolute $c_0>0$ we have $1\le j\le w-D$ since $D\le Cna$. Apply the [disjoint blocks bound (6)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) to the $j$ shifts of $Q$. It uses only primitivity, degree and the nonzero constant coefficient. This gives
~~~math
        E(w-D)\ge E(j)\ge
           \frac D2\ln\left\lfloor\frac{j+D}{D}\right\rfloor-jH
           \ge \frac D2 L-O(D)\gg DL .                               \tag{11}
~~~

## The longer word forces a lower bound on the measure

Take the shifts of this same $Q$ through width $qn$. The [projected cube inequality (5)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) gives
~~~math
 \begin{aligned}
         (q-1)S&<\ln Y_q\le \ln|S_{qn}(x)|
          \\ &\le (qn-D)H+E(qn-D)+D\ln2+\tfrac12\ln\binom{qn}{D}.
 \end{aligned}                                                       \tag{12}
~~~
Here $w-D\ge4D$. The [Gram increment bound following (2)](the-gram-increments-of-every-factor-from-one-short-block.md) with both polynomials equal to $Q$ gives
~~~math
                 E(qn-D)\ll (E(w-D)+D)(1+\ln q).
~~~
Also
~~~math
       D\ln(qn/D)=D(L+2\ln q)+D\ln(S/(qD))
              \le 3DL+S/(\mathrm e q).
~~~
This is where only a bound on $DL$ is needed even when $\ln n$ is much larger than $L$. Put $R=S-nH$. By (10)–(11) we have $DL+E(w-D)\ll R+C'S/q$ since $n/w\le2$. Hence by (12) and the binomial bound $\binom{qn}D\le(\mathrm e qn/D)^D$,
~~~math
       qR\le S+C\ln q\,(R+C' S/q)+O(S/q).
~~~
Moving $C R\ln q$ to the left gives
~~~math
            R\le S/q+O(S\ln q/q^2),\qquad
            DL+E(w-D)\ll S/q,
~~~
the latter by (10)–(11). The same Gram bound at width $n$ gives $E(n-D)\ll S/q$. This proves (2) and the codimension bound in (3).

We also obtain $S-s_n\ll S/q$. By [concavity in width](sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field), the cost at $qn$ is at most $q B_u(n)$. Its codimension is at most $D$. Applying the projected cube bound to that minimizer as in (12) gives $(q-1)S<q B_u(n)+O(S/q)$, and (9) proves the assertion.

## A factor controlling the modular fibers

Take $W=c_1 qL/a$ with $c_1$ a sufficiently small positive constant and put $t=\max(W,v)$. Testing $M_v$ at threshold $t$, and using the codimension bound and $B_v\ll S$, gives
~~~math
          B_t(n)\le B_v+kW\ll S+c_1 n.
~~~
Choose $c_1$ small and then $q$ sufficiently large so that $2B_t(n)<\ln p$. By concavity this gives $B_t(l)<\ln p$ for every $n\le l\le2n$. At width $n$ we have $k_t(n)\le k_v(n)=k$ by the inclusion property. As before there is a width $n\le l<n+k$ with equal codimensions at $l,l+1$ for threshold $t$. Here $n+k<2n$. At $l$ the minimizing lattice consists of the multiples of a primitive integral polynomial $G$ of degree at most $k$ with $G(x)=0\bmod p$. Since the padded $M_u(w)$ lies in $M_t(l)$, we have $G\mid Q$.

Take an irreducible monic factor $P$ of $G$ vanishing at $x$ modulo $p$. It cannot be cyclotomic. Otherwise its order would be at least $n$ by reduction. The first $n-D$ shifts of $Q$ would have log volume at least $(n-D)(\ln2)/3$ by the [complex cycle bound (2)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), contradicting (2). This proves (3).

Here is the comparison on all masks. Let $\alpha$ be any root of $P$. For every subset of the first $n$ positions and digits between zero and $\lfloor e^{W/2}\rfloor$, the number of distinct values at $\alpha$ above any given value at $x$ is at most
~~~math
                           \exp(Cn e^{-W/2}).                          \tag{13}
~~~
If $n<e^W$ the two partitions agree exactly. For ordinary binary digits $n<e^{2W}$ suffices.

To prove this, project orthogonally off $M_t(n)$ by $\pi_t$. Equality under projection implies equality at $\alpha$ because all rows of $M_t(n)$ are divisible by $G$ after padding. Equality at $\alpha$ implies equality at $x$. Subtract one representative in a modular fiber. After projection and scaling by $e^{-t}$ all differences are in the lattice
$D'=e^{-t}\pi_t\Lambda(n)$, with norms at most $\sqrt n e^{-W/2}$. Every positive rank sublattice of $D'$ has covolume at least one by the minimizing property. In particular a radius below one gives only the zero vector, and for binary digits the radius can be replaced by $\sqrt n e^{-W}$. In general apply the [weakly stable Gaussian estimate (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at parameter $e^{-W/4}$. The log number of points in the first ball is at most
~~~math
            \tfrac12 n e^{-W/2}
                   -n\ln(1-\exp(-c e^{W/2}))\ll n e^{-W/2}.
~~~
This proves (13). The rank bound in (3) supplies the factor $qL$ in $W$. Neither (2) nor (13) rules out failures with $q\to\infty$.
