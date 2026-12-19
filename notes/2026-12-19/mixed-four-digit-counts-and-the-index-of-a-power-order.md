# Mixed four-digit counts and the index of a power order

In the sum of a binary word and a scalar multiple of another, keep only every $`q`$th site of the first word. The growth as the scalar increases detects the invariant factors of a finite additive group. Its order is the index of the power order $\mathbb Z[\beta^q]$ in $\mathbb Z[\beta]$. The delays of the first crossings for different prime bases spend disjoint parts of this index. In particular, if the stride loses $D$ in log size, at least one of the bases $2,3,5$ must cross early by $D/6$ in the scale of log counts, up to the error of the ordinary binary volume estimate.

## The two mixed counts

Use the [near-minima in the original prime](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. At bit length $n=2^j$ let $B$ be all binary sums of $1,y,\ldots,y^{n-1}$ in the field of $p$ elements. Put

~~~math
 S=\ln|B|,\quad Q=2S-\ln|B+y^n\cdot B|,\quad
 \rho=S/n,\quad T=\ln(1/\rho),\quad
 \delta=d+QT\rho^{2/5},
~~~

where $d$ is the degree of the unit $\beta$ lifting $y$. Thus $Q=o(S)$, $d\ll Q\rho^{1/3}/T$, $\delta\ll Q\rho^{1/3}/T$ and $d\ln n=o(S)$. Fix any integer $q\ge2$ with $\ln q=o(T)$. The power $\beta^q$ generates the same field. Write

~~~math
 O=\mathbb Z[\beta],\qquad O_q=\mathbb Z[\beta^q],\qquad
 \iota_q=\ln [O:O_q],\qquad
 L=\{x\in O:xO\subseteq O_q\}.
~~~

Let $R$ be the subset sums on positions divisible by $q$. Let $C$ be the intersection over the $q$ residue classes of the sets of **signed** sums on that single class, with digits $-1,0,1$. Thus $C$ records the common value on each class, and $q\cdot C$ is the set of balanced totals. Set

~~~math
  S_X=\ln|X|\quad(X=R,C),\qquad D=S-S_R,\qquad
  J_R(a)=\ln[O:O_q+aO],\qquad J_C(a)=\ln[O:L+aO].
~~~

**Theorem 1.** For all positive integers $a$ with $d\ln(3+a)\le n/4$,

~~~math
 \boxed{\displaystyle
 \ln |X+a\cdot B|
     =S+\min\{S_X,\ d\ln a-J_X(a)\}+O(\delta_X),\qquad
          \delta_R=\delta,\quad\delta_C=q\delta .}                   \tag{1}
~~~

The dot denotes scalar multiplication. For $X=R$ the digits on the stride are $0,1,a,a+1$ and off the stride they are $0,a$. In the range $d\ln a\le S_X$, the deficit from $S+d\ln a$ measures $J_X(a)$ to error $O(\delta_X)$. In particular if $h_i$ are the invariant factors of $O/O_q$, including ones, then

~~~math
 J_R(a)=\sum_i\ln\gcd(a,h_i),\qquad
 J_R(a)\le J_C(a)\le 2J_R(a).                                        \tag{2}
~~~

In the primary direction $a=b^k$ for a prime $b$, the exact increment of $J_R$ from $k-1$ to $k$ is $\ln b$ times the number of invariant factors divisible by $b^k$. The errors in (1) need not resolve one increment.

### What happens at the first crossing

For a fixed prime base $b$ and $X=R,C$ take

~~~math
      k_X(b)=\min\{1\le k\le n:
              \ln|X+b^k\cdot B|\ge S+S_X/2\}.
~~~

Both crossings occur, and

~~~math
    d k_X(b)\ln b
       =S_X/2+J_X(b^{k_X(b)})+O_b(\delta_X).                         \tag{3}
~~~

For any fixed set $\mathcal P$ of $r$ distinct primes,

~~~math
 \boxed{\begin{aligned}
   \sum_{b\in\mathcal P}
       (d k_R(b)\ln b-S_R/2)_+ &\le \iota_q+O_{\mathcal P}(\delta),

   \\ \sum_{b\in\mathcal P}
       (d k_C(b)\ln b-S_C/2)_+ &\le 2\iota_q+O_{\mathcal P}(q\delta),

                       \\ \iota_q+d\ln q &\le D+O(\delta).
 \end{aligned}}                                                       \tag{4}
~~~

Indeed the first two inequalities follow from (3) since relatively prime scalars detect disjoint primary components and $[O:L]=[O:O_q]^2$, proved below. In particular

~~~math
    \min_{b\in\{2,3,5\}}d k_R(b)\ln b
            \le S/2-D/6-(d/3)\ln q+O(\delta).                         \tag{5}
~~~

For the full set $B$ the [ordinary four-digit formula](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#a-test-with-four-digits) puts the corresponding first crossing at $S/2+O_b(\delta)$ in this scale. Thus (5) rules out keeping all three crossings within $o(D)$ of the full ones when $D/\delta\to\infty$. The argument does not require the scalar parts of the index to be small individually.

Here are the volume and size facts used in (3) and (4). Write $Z$ for the image of the real unit cube centered at zero on the full word in $O\otimes\mathbb R$, and $Z_i$ for that image using only residue $i$ modulo $q$. Normalize volume by $O$. By the [binary volume formula (3)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#binary-support-and-the-volume-of-the-projection),

~~~math
                   \ln\mathrm{vol}\,Z=S+O(\delta).
~~~

Each $Z_i$ contains the unit cell of a basis of $\beta^i O_q$, since $qd=o(n)$. Translating this cell by the digit sums of that residue gives disjoint interiors inside a translate of $2Z_i$. Each residue has binary log count at least $S_R-\ln 2$, because the lengths differ by at most one. Thus $`\ln\mathrm{vol}\,Z_i\ge S_R+\iota_q-(d+1)\ln 2`$. Brunn–Minkowski on $Z=\sum_i Z_i$ gives the last line of (4).

By the [ordinary balanced count and the single-stride comparison](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#return-to-all-prescribed-moduli), $S_C=S+O(Q)$ and $D=O(Q)$. In particular $\iota_q=o(S)$. At $k=\lceil S/(d\ln b)\rceil$ the scalar obeys the norm restriction in (1) and both mixed counts exceed their crossing levels by (1) and (2). The first crossings tend to infinity by the same formula. Use (1) on the two sides of a first crossing, noting that $d k\ln b-J_X(b^k)$ increases by between zero and $d\ln b$ per step. Indeed this expression is the log size of the reduction of $O_q$ or $L$ modulo $b^k O$. This proves (3).

### A version using ordinary counts alone

Let $m$ be the first crossing for the full binary set in base two. Put

~~~math
          G_X(a)=\ln |B+a\cdot B|-\ln |X+a\cdot B| .
~~~

Through $a\le 2^m$ we have $G_X(a)=J_X(a)+O(\delta_X)$, since $dm\ln 2=S/2+O(\delta)$ and $S_X\sim S$. Thus for any $a,b$ with $`\mathop{\mathrm{lcm}}(a,b)\le 2^m`$,

~~~math
 G_X(a)+G_X(b)=G_X(\gcd(a,b))+G_X(\mathop{\mathrm{lcm}}(a,b))
                                    +O(\delta_X).
~~~

Indeed this holds exactly for the index terms by the invariant factor formula, applied also to $O/L$. The exponents of each prime in a gcd and lcm are the two original exponents in increasing order.

At the stride crossings (3) gives $d k_R(b)\ln b=S/2+O_b(Q)$. The full four-digit formula is therefore still below its saturation level there, giving

~~~math
 \boxed{\displaystyle
 \min_{b\in\{2,3,5\}}\ln|B+b^{k_R(b)}\cdot B|
       \le \tfrac32 S-\tfrac16(S-\ln|R|)+O(Q\rho^{1/3}/T).}
~~~

Here $k_R(b)$ is defined by the mixed count above. This follows by (5), dropping the favorable term involving $\ln q$. Every quantity in this last test can be read at the original prime.

## Concavity in the Lewis metric

For later use we give a width comparison valid for any algebraic unit $\gamma$ of degree $d$. In the power basis of $\mathbb Z[\gamma]$ let $v_i$ be the column of $\gamma^i$. Use the [Lewis norm at width w](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) and write $H_w$ for minus the log covolume of the order. Then $H_d=0$ and the successive differences of $H_w$ are nonnegative and nonincreasing for $w\ge d$. In particular

~~~math
               H_{w+l}-H_w\le \frac{l H_w}{w-d}
                          \qquad(w>d,\ l\ge0).                       \tag{6}
~~~

To prove concavity, give a spanning list of nonzero columns positive scalar weights $t_i$. Use the metric for the columns $t_i v_i$. Its matrix is $M^{-1}$, where

~~~math
       M=\sum_i\frac{t_i v_i v_i^{\mathsf T}}{\omega_i},\qquad
       \omega_i^2=v_i^{\mathsf T}M^{-1}v_i,\qquad
       H=\tfrac12\ln\det M,\qquad \sum_i t_i\omega_i=d .
~~~

The last equality follows by taking a trace. Here $\omega_i$ measures the unscaled column. These equations also allow some zero $t_i$ as long as the positive columns span. Indeed the iteration for the logarithms of the $\omega_i$ is a contraction of factor $1/2$ in sup norm by positive semidefinite comparison. It is increasing in the starting logarithms and decreasing in the $t_i$. The fixed point therefore decreases coordinatewise on adding columns, viewed as raising their coefficients from zero. It is differentiable in the positive coefficients by the implicit function theorem, since the derivative in the iterated variables has norm at most $1/2$, and continuous at the allowed endpoints. Differentiating gives

~~~math
      2\,\mathrm d H=\mathrm{tr}(M^{-1}\mathrm d M)
        =\sum_i\omega_i\,\mathrm d t_i-\sum_i t_i\,\mathrm d\omega_i
        =2\sum_i\omega_i\,\mathrm d t_i .
~~~

Consequently adding one last column costs the integral of its norm as its coefficient runs from zero to one. The cost can only decrease when the background list grows. Compare adjoining $v_{w+1}$ to $v_1,\ldots,v_w$ with adjoining it to $v_0,\ldots,v_w$. The first cost is $H_{w+1}-H_w$ by the common unimodular shift and the second is $H_{w+2}-H_{w+1}$. This proves concavity. The initial power basis gives $H_d=0$ directly.

### A comparison for subgroups stable under a power

Write $H_w$ now for the metric of $\beta$ in $O$. For any positive $l\le1/\rho$ for which $\mathbb Q(\beta^l)=\mathbb Q(\beta)$, and any additive subgroup $J\subseteq O$ stable under multiplication by $\beta^l$, put $I=\ln[O:J]$, allowing infinity. If $\pi_J$ denotes reduction, the native binary set satisfies

~~~math
        \ln|\pi_J B|=\min(S,I)+O(\delta),\qquad
        \ln\max_z |B\cap(z+J)|=(S-I)_++O(\delta).                   \tag{7}
~~~

Here and below we identify $B$ with its native lift when reducing modulo a subgroup of $O$. To see (7), the zonotope argument in the linked metric construction gives

~~~math
         H_n\le\ln\mathrm{vol}\,Z\le S+O(\delta),\qquad
         H_{n+ld}\le S+O(\delta)
~~~

by (6), since $`ld\,S/(n-d)=O(d)`$. At widths $n,n+l,\ldots,n+ld$ take the greatest-rank maximizer of minus log covolume over sublattices of $J$, including zero. Both the identity and multiplication by $\beta^l$ are contractions between successive metrics. By the [rank argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks), the next maximizer contains the previous one and its image under multiplication by $\beta^l$. Hence any nonzero proper rational span grows strictly by irreducibility. A nonzero initial maximizer forces the last one to be all of $J$, of full rank, by primitivity. The initial maximum is therefore at most $(H_{n+ld}-I)_+$.

The [lattice ball estimate (2)](linear-equations-on-several-binary-words.md#counting-in-balls) bounds the log count in $J$ in the width-$`n`$ ball of any fixed constant times $\sqrt d$ by this maximum plus $O(d)$. Differences in a single fiber have norm at most $\sqrt d$. This gives the fiber upper bound and hence the image lower bound. The opposite inequalities follow from cardinalities. No ideal condition in the full order is used.

## The lattice of common residue values

Let $P,P_q$ be the monic minimal polynomials of $\beta,\beta^q$. The conductor is principal in $O$,

~~~math
              L=cO,\qquad c=P_q'(\beta^q)/P'(\beta).                  \tag{8}
~~~

Indeed the trace dual of a monogenic order generated by $\gamma$ with minimal polynomial $G$ is $G'(\gamma)^{-1}\mathbb Z[\gamma]$. To verify this, Lagrange interpolation expresses $\mathrm{Tr}(f(\gamma)/G'(\gamma))$ as the top coefficient of the remainder of $f$ modulo $G$. The resulting pairing on two power bases is integral and has ones on the antidiagonal with zeros before it, so it is unimodular. Now $xO\subseteq O_q$ is equivalent by trace duality to $x O_q^\vee\subseteq O^\vee$, or $(x/c)O_q\subseteq O$, which is exactly $x\in cO$.

Moreover division by $P_q'(\beta^q)$ identifies $O_q/L$ with $O_q^\vee/O^\vee$, the character dual of $O/O_q$ via the trace modulo one. This proves $[O:L]=[O:O_q]^2$. The exact sequence

~~~math
      0\longrightarrow O_q/L\longrightarrow O/L
                           \longrightarrow O/O_q\longrightarrow 0
~~~

remains right exact after quotienting by $a$ times each group. The two outside groups have the same invariant factors. Thus the log size of the middle group after this quotient is between one and two times that of the last, which proves (2).

We detail how $L$ occurs in $C$. Set

~~~math
     F(X)=P_q(X^q),\qquad D_0(X)=F(X)/P(X).
~~~

The roots of $F$ are all rotations of the roots of $P$ by $`q`$th roots of unity, without repetition by preservation of degree. Equality of all residue sums of a signed word at $\beta$ is equivalent by Fourier inversion to divisibility by $D_0$. The same criterion holds for every class comparison at $y$ by lifting. The lattice of remainders of multiples of $D_0$ modulo $F$ maps under evaluation at $\beta$ and division by $q$ bijectively onto $L$. Indeed

~~~math
              D_0(\beta)/q=\beta^{q-1}c
~~~

by differentiation, and $\beta$ is a unit. Thus $C$ is carried by this lattice via the indicated identification. All native and modular comparisons for (1) agree. Each common value can be represented by its residue-zero word alone. For equalities of residue values or of mixed sums the log of a nonzero norm of a difference is at most

~~~math
        d\ln(8n(3+a))+n\ln M(\beta)\le n/4+o(n)<\ln p.
~~~

Reduction and lifting therefore preserve the equivalence classes of all inputs involved.

## Projecting the short word and the common value

Put $\Gamma_R=O_q$, $\Gamma_C=L$. We prove for $X=R,C$ and every finite-index subgroup $J\subseteq\Gamma_X$ stable under multiplication by $\beta^q$ for $R$, or by $\beta$ for $C$,

~~~math
           \ln|X\bmod J|
                 =\min(S_X,\ln[\Gamma_X:J])+O(\delta_X).             \tag{9}
~~~

For $R$ take the Lewis metric of the powers of $\beta^q$ in $O_q$, at width $w=\lceil n/q\rceil$. Write $`H'_v`$ for its minus log covolume at width $v$. We have

~~~math
                     H'_{w+d}\le S_R+O(\delta).                       \tag{10}
~~~

To see this, apply the [binary volume estimate (3)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#binary-support-and-the-volume-of-the-projection) at the original width $n$ to $F=P_q(X^q)$ using all $q$ rotations. In the power basis modulo $F$ the $q$ residues occupy disjoint coordinate blocks. Each block is the remainder space for $P_q$ on $w$ or $w-1$ powers. The log count is at most $q S_R$ and the log volume is the sum of the block log volumes. Each block log volume dominates $`H'_{w-1}`$ by the zonotope bound and monotonicity. The error for the full $F$ is $O(q\delta)$, so $`H'_{w-1}\le S_R+O(\delta)`$. Now use (6) to advance $d+1$ sites at a cost $O(d q\rho)=O(d)$, since $qd=o(n)$ and $S_R\le S$. This proves (10). The rank and ball proof of (7), with step one in this metric and shift $\beta^q$, proves (9) for $R$.

For $C$ use the Lewis metric of $F$ restricted to the lattice of multiples of $D_0$ and transported to $L$ by (8). The [restricted metric estimate (5)](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#ball-counts-in-a-space-of-dimension-d) gives minus log covolume at width $n+2d$ at most $S_C+O(q\delta)$. In that estimate the counted values are the totals $q\cdot C$, so the count is unchanged. Transporting both the metric and the lattice preserves covolume. The unit shift on this lattice is multiplication by $\beta$. Each signed input has length at most $\sqrt{qd}$ at width $n$. Apply the same rank argument with step one and the ball estimate in ambient dimension $qd$ to obtain (9) for $C$. This uses $O(qd)$ for the ball error, within $O(q\delta)$.

## Passing to four digits

Use (9) with $J=\Gamma_X\cap a O$. The index in $\Gamma_X$ has logarithm $d\ln a-J_X(a)$, since the image of $\Gamma_X$ in $O/aO$ has precisely that log size. It remains to show

~~~math
      \ln |X+a\cdot B|=S+\ln|X\bmod aO|+O(\delta).                    \tag{11}
~~~

One representative of each residue supplies a disjoint translate of $a\cdot B$. Conversely, for all $x$ in one residue fix a representative $x_0$. The outputs in that residue, after subtracting $x_0$ and dividing by $a$, belong to the lattice $O$ and have width-$`n`$ norm at most $3\sqrt d$. In fact both $R$ and $C$ have representatives with signed digits at the original sites. The ball estimate in the proof of (7) with $J=O$ gives log count at most $S+O(\delta)$ in this ball. Summing over residues proves (11) and then (1).

The reduction to one ordinary count in (11) also works for every subset of the signed binary values. The additional input for (1) is the identification and quantitative projection of the two lattices. These estimates leave open whether one can force a separation from the required scalar profiles at a near-minimum.
