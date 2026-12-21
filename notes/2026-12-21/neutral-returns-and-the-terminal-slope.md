# Neutral returns and the terminal slope

## A Salem case with no terminal affine interval

Let $\theta$ be a Salem number of degree $d=2+2k$, with minimal polynomial $F$ and $H=\ln\theta$. Its conjugates are $\theta,\theta^{-1}$ and the pairs $z_i,\bar z_i$ of modulus one for $1\le i\le k$. On the character torus of the additive group $\mathbb Z[\theta]$ use Haar probability and write the characters in turns. Put

~~~math
 \begin{aligned}
 P(t)&=\lim_{N\to\infty}\frac1N\ln\int
   \exp\left(t\sum_{n=0}^{N-1}\cos(2\pi\chi(\theta^n))\right)d\chi,
       & f(t)&=t-P(t),
 \\ I(s)&=\sup_{t\ge0}\{st-P(t)\}, & 0&\lt s\le1 .
 \end{aligned}
~~~

We use the [existence of the scalar pressure](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#two-scalar-transforms). All constants below may depend on the fixed unit.

**For degree four**, set $\gamma=\ln(3/2)/\ln3$. There are $c,C>0$ such that

~~~math
 \boxed{\displaystyle
     e^{-C(1+t)^{1/\gamma}}\le H-f(t)\le C e^{-ct}
                         \qquad(t\ge0).}                              \tag{1}
~~~

In particular $f$ never reaches $H$ at finite $t$. We have $I(1)=H$ and for small $u>0$,

~~~math
    c\big(\ln(1/u)\big)^\gamma
         \le \frac{I(1)-I(1-u)}{u}\le C\ln(1/u).                      \tag{2}
~~~

Thus $I$ has infinite terminal slope. For $H<\ln2$ the [summand threshold theorem](near-maximal-mass-and-the-summand-threshold-at-every-unit.md#the-conclusion) now gives $J_\infty(s)=I(s)$ at **every** fixed $0<s<1$ for such a degree-four unit.

In fact at every Salem number the upper estimates improve to

~~~math
       H-f(t)\le C_A e^{-At}\quad\text{for every }A>0,
       \qquad H-I(1-u)=o\big(u\ln(1/u)\big).                         \tag{3}
~~~

We give a necessary and sufficient polynomial criterion for strict inequality $f(t)<H$ in every degree and verify it when $k=1$. The argument gives no uniform estimate as the degree grows.

## A bound from the recurrence

The first $d$ turns of an orbit are Haar coordinates since $1,\theta,\ldots,\theta^{d-1}$ form an integral basis of the additive group in use. The orbit satisfies the recurrence of $F$ modulo one. The real linear recurrence map on $d$ consecutive entries is diagonalizable with a one-dimensional expanding eigenspace of factor $\theta$, a contracting eigenspace and bounded powers on the neutral space.

In particular, for $0<\rho<1/4$ the Haar measure of characters with all the first $N$ turns of distance at most $\rho$ from zero is at least $c\rho^d e^{-HN}$. Take a box of side $c_0\rho\theta^{-N}$ along the expanding eigenvector and $c_0\rho$ along the others in real eigenspace coordinates. This gives $P(t)\ge t-H$ by taking $N\to\infty$ and then $\rho\to0$.

Represent the turns by $y_n\in[-1/2,1/2)$ and write $F(X)=\sum_{j=0}^d F_j X^j$. For $0\le n<N-d$ let $w_n=\sum_{j=0}^d F_j y_{n+j}$. These integers lie in a fixed finite alphabet. We have

~~~math
   \#\{n:w_n\ne0\}\le\sum_n |w_n|^2
     \le \|F\|_1^2\sum_{n\lt N}|y_n|^2
     \le \frac{\|F\|_1^2}{8}\sum_{n\lt N}(1-\cos(2\pi y_n)).
~~~

Each fixed word of integers $w_n$ has Haar measure at most $C e^{-HN}$. Indeed the difference of two representative sequences in this cell satisfies the real homogeneous recurrence and has entries bounded by one. Its initial expanding coordinate is $O(\theta^{-(N-d)})$ by applying the recurrence to the last $d$ entries, and the other initial coordinates are bounded. The volume bound follows in the initial Haar coordinates. Summing the exponential weight over words gives

~~~math
                    P(t)\le t-H+\ln(1+C e^{-8t/\|F\|_1^2}).
~~~

This proves the upper bound in (1) and $I(1)=H$. For (2) use

~~~math
            H-I(1-u)=\inf_{t\ge0}\{ut+H-f(t)\}.
~~~

Taking $t$ a sufficiently large multiple of $\ln(1/u)$ gives the upper bound. Given the lower estimate in (1), split the infimum at $t=c_1(\ln(1/u))^\gamma$ with $c_1$ small. Below that point $H-f(t)\ge\sqrt u$ for small $u$, and above it $ut$ suffices.

## The cost of an isolated large turn

Write $`\tau=1/\|F\|_1`$. We show that any turn of distance at least $\tau$ from zero forces arbitrarily large total squared distance in a bounded window. A compactness proof follows from [absence of a nontrivial homoclinic character](many-summands-and-homoclinic-characters.md#why-the-restriction-to-hyperbolic-units-matters). Indeed otherwise a limiting orbit would have such a turn at the origin and finite sum of squared distances in both directions. We give an explicit recursion for the size of the window.

Suppose a centered orbit has $|y_0|\ge\tau$, $|y_n|<\tau$ for $L<|n|\le R$ and $\sum_{|n|\le R}|y_n|^2\le A$, with $L\ge d$ and $A\ge1$. We claim

~~~math
                            R\le A e^{C L}.
~~~

Assume instead that $R>A e^{C L}$ for a sufficiently large constant $C$. The integers $w_m$ from the recurrence vanish on $[-R,R-d]$ outside $[-L-d,L]$. Choose $a$ in $[-R,-R/2]$ and $b$ in $[R/2,R-d]$ so the $d$ entries starting at each of them have magnitudes $O(\sqrt{A/R})$, by averaging disjoint groups. Put

~~~math
             Q(X)=\sum_{m=-L-d}^{L} w_m X^{m+L+d}.
~~~

For a neutral root $z$, $Q(z)=z^{L+d}\sum_{m=a}^{b-1}w_m z^m=O(\sqrt{A/R})$. On expanding the latter sum all interior entries cancel by $F(z^{-1})=0$, leaving only the two chosen groups at the ends. Every other conjugate value is at most $e^{C_0 L}$ by the degree and bounded coefficients. For large $C$ the integer norm forces $Q(z)=0$. Hence $Q=FU$ with $U$ an integer polynomial of degree at most $2L$, allowing $U=0$.

Put $u_n=[X^{n+L}]U$, zero for $|n|>L$. Reciprocity gives $\sum_{j=0}^d F_j u_{m+j}=w_m$ on $[a,b)$. Thus $y-u$ solves the real homogeneous recurrence there and is $O(\sqrt{A/R})$ in the two end groups. Its value at zero is also $O(\sqrt{A/R})$ by propagating the contracting and neutral coordinates from the left and the expanding coordinate from the right. Since $u_0$ is an integer this contradicts the large turn at zero.

Consequently there are radii $R_0=d$, $R_{j+1}=\lceil e^{C_1 R_j}\rceil$ such that any such turn forces squared distance sum at least $2^j\tau^2$ within radius $R_j$. Induct on $j$. If the bound fails at the next radius, use $L=3R_j$, $R=R_{j+1}-R_j$, $A=2^{j+1}$ in the preceding estimate. For sufficiently large $C_1$ it forces a second large turn at distance between $3R_j$ and $R_{j+1}-R_j$. The two disjoint radius-$`R_j`$ windows contradict failure of the new bound.

Now divide the recurrence word $w_m$ into blocks of length $R_j+d+1$. Each nonzero block has a turn of distance at least $\tau$ in the block or the next $d$ positions. Omit at most four boundary blocks to keep the radius-$`R_j`$ windows inside $[0,N)$. Within any residue class of block indices modulo four the resulting windows are disjoint. Using the largest such class, $l$ nonzero blocks force cosine defect sum at least $c 2^j(l-4)$. Each block has at most $e^{C_2 R_j}$ possible words. Summing the weights with the same cell volume bound as before and taking $N\to\infty$ at fixed $j,t$ gives

~~~math
                 H-f(t)\le\ln\big(1+e^{C_2 R_j-c2^j t}\big).
~~~

This proves the first part of (3) by fixing $j$ sufficiently large for the chosen $A$. Taking $t=\ln(1/u)/A$ in the formula for $H-I(1-u)$ and then letting $A\to\infty$ proves the second part.

## A criterion using all the neutral conjugates

For a nonzero integer polynomial $A$ of degree $L$ write

~~~math
         \frac{A(X)}{F(X)}=\sum_{n\in\mathbb Z} a_n X^n,
                           \qquad \theta^{-1}<|X|<1.
~~~

The coefficients are real. Partial fractions give, for $n>L$, a neutral part

~~~math
        \ell_n(A)=-2\Re\sum_{i=1}^k
                    \frac{A(z_i)}{F'(z_i)} z_i^{-n-1}.
~~~

Use this same formula for $\ell_n(A)$ at every integer $n$. Put

~~~math
 \begin{aligned}
   r_n(A)&=a_n-\mathbf1_{n>L}\ell_n(A), &
     E(A)&=\sum_{n\in\mathbb Z}r_n(A)^2,
   \\ B(A)&=1+L+\ln(1+\|A\|_1), &
     \epsilon(A)&=\max_i|A(z_i)|.
 \end{aligned}
~~~

Here $`\|A\|_1`$ is the sum of absolute coefficient values. The non-neutral tails satisfy

~~~math
     |r_n(A)|\le C\|A\|_1\theta^{-\mathop{\mathrm{dist}}(n,[0,L])}
                              \qquad(n\notin[0,L]).                  \tag{4}
~~~

Indeed $1/F$ has a negative tail from the root $\theta^{-1}$ and a nonnegative tail from the other roots, and multiplication by $A$ translates these coefficients. In particular $E(A)$ is finite.

Assume $0<\epsilon(A)\le\epsilon_0$ for a sufficiently small fixed $\epsilon_0$. We claim that for any integer $D\ge C B(A)$ with $D\epsilon(A)^2\le1$,

~~~math
      H-f(t) \ge \frac{\ln(D/B(A))-C-Ct(1+E(A))}{D}.                 \tag{5}
~~~

Thus it suffices for strict inequality at every finite $t$ to find a sequence with

~~~math
      \frac{\ln(1/(B(A)\epsilon(A)^2))}{1+E(A)}\longrightarrow+\infty.
                                                                         \tag{6}
~~~

Take $D=\lfloor\epsilon(A)^{-2}\rfloor$ in (5).

To prove (5), observe first that the sequence $a_n$ modulo one gives a character orbit. The coefficient identity $F\sum_n a_n X^n=A$ and reciprocity give the recurrence modulo one. Conversely the first $d$ entries determine the character and hence all entries, since $\theta$ is a unit. Some entry has distance at least $`\tau=1/\|F\|_1`$ from the nearest integer. Otherwise the centered representatives would satisfy the real recurrence everywhere, since their integer forcings have modulus less than one. On the negative tail the representatives equal $a_n$ by (4) and decay to zero. A bounded real solution on the entire line decaying at the negative end must vanish by the eigenspace decomposition. This would make every $a_n$ integral. On the positive tail $|a_n|<1/2$ eventually for small $\epsilon_0$, so both tails would be zero eventually and $F$ would divide $A$ in the Laurent ring, contrary to $\epsilon(A)>0$.

Use a guard of length $`G=\lceil C_1(1+\ln(1+\|A\|_1))\rceil`$ on both sides of $[0,L]$. By (4) the sum of $|r_n|$ outside $[-G,L+G]$ is at most $\tau/100$ for large $C_1$. We may assume $\sup_n|\ell_n|\le\tau/100$ as well. A peak of distance at least $\tau$ therefore lies inside that guarded interval.

For any positive integer $J$, divide $[0,JD)$ into $J$ intervals of length $D$. In each, choose one translated guarded interval from a fixed list of disjoint slots. There are at least $D/(C_2 B(A))$ choices per interval. Call the chosen translations $m_1,\ldots,m_J$ in increasing order. We form an orbit by adding the translates $a_{n-m_j}$ with suitable signs.

The signs can be chosen so that **every prefix** of the complex vectors

~~~math
         \left(\frac{A(z_i)}{F'(z_i)}z_i^{m_j-1}\right)_{i=1}^k
~~~

has signed sum of norm $O(\epsilon(A))$. Here is the elementary balancing argument in real dimension $2k$. Insert vectors one at a time with coefficient zero, keeping the total weighted sum zero. Whenever more than $2k$ coefficients are strictly inside $[-1,1]$, use a real dependence among the corresponding vectors to move these coefficients until one reaches an endpoint. Freeze coefficients at endpoints. At the end round the remaining coefficients arbitrarily to signs. For each prefix only the at most $2k$ unfrozen coefficients at its completion can have changed, each by at most two. This proves the bound. Since the translates of the neutral tails begin in the same order, their total signed contribution at any $n$ is $O(\epsilon(A))$. Decrease $\epsilon_0$ so this too is at most $\tau/100$.

The sum of the signed translates of $r$ inside their own guarded intervals has squared norm at most $J E(A)$ by disjointness. The sum of their portions outside those intervals has supremum at most $\tau/100$ since the offsets are distinct, and absolute sum at most $J\tau/100$. Its squared norm is $O(J)$. The neutral part on $[0,JD)$ has squared norm $O(JD\epsilon(A)^2)=O(J)$. Thus the total sum of squared turn distances is at most $CJ(1+E(A))$.

Two distinct choices of slots give orbits separated in at least one turn by $\tau/2$. Use the translated peak in a slot occupied only in the first choice. All other contributions there in either orbit are small by the guard and neutral estimates. This works even if the two sign choices differ everywhere.

Take disjoint translates about these orbits of the small-turn box from the recurrence bound, of radius $\rho=\min(\tau/10,D^{-1/2})$. Each has Haar measure at least $c\rho^d e^{-HJD}$. The sum of squared turn distances on each is still at most $CJ(1+E(A))$, since $JD\rho^2\le J$. Now $1-\cos(2\pi y)\le 2\pi^2 y^2$. Integrating over the boxes and taking $J\to\infty$ at fixed $A,D$ proves (5).

## The converse by matching two orbit segments

In fact (6) is **equivalent** to $f(t)<H$ for every finite $t$. We prove this using distinct low-cost orbit segments. Fix $t>0$ for which $\Delta=H-f(t)>0$ and take $N$ sufficiently large at fixed $t$. Use the maximum turn distance over $[0,N)$ as the metric. Choose a fixed $0<\rho<\tau/4$ with $2\pi t\rho<\Delta/8$.

A maximal $\rho$-separated set covers by balls of radius $\rho$. Each ball has measure at most $C e^{-HN}$, by applying the homogeneous recurrence to centered turn differences of size at most $\rho$. Write $V$ for the sum of the first $N$ cosine defects $1-\cos(2\pi y_n)$. The change of $tV$ inside such a ball relative to its center is at most $\Delta N/8$. Since $\int e^{-tV}\ge e^{(-H+7\Delta/8)N}$, summation over centers and grouping by $W=\lfloor V\rfloor$ yield some $W$ with

~~~math
                \ln M\ge tW+\Delta N/2,
~~~

where $M$ is the number of centers in that group. There are at most $2N+1$ groups.

Match the first and last $d$ centered turns among these $M$ representatives. Partition each real coordinate into intervals of length at most $\xi=M^{-1/(3d)}$ with at most $2/\xi$ intervals. There are fewer than $M$ joint cells for large $N$. Take distinct representatives $y,y'$ in one cell and put $Y(X)=\sum_{n=0}^{N-1}(y_n-y'_n)X^n$. Decompose

~~~math
                  FY=A+R
~~~

by taking the coefficients of degrees $d,\ldots,N-1$ into $A$. They are integral by the recurrence and reciprocity. The other coefficients, in $R$, have absolute sum $O(\xi)$ by the matched boundary groups.

All Laurent coefficients of $1/F$ in the chosen annulus are bounded, by the same partial fractions as in (4). Thus $A/F=Y-R/F$ has coefficients within $O(\xi)$ of those of $Y$. If $F$ divided $A$, its quotient would be integral by monicity. This contradicts the separation by $\rho$ for large $N$. In particular $A$ is nonzero and

~~~math
              0<\epsilon(A)\le C\xi,\qquad B(A)\le C N .
~~~

The neutral estimate follows by evaluating $FY=A+R$ at the roots on the circle. On $[0,N+d)$ the sequence $r(A)$ differs from the coefficients of $Y$ by $O(\xi)$, including the possible neutral subtraction. On the negative tail the coefficients of $R/F$ have squared sum $O(\xi^2)$ by exponential decay. On $[N+d,\infty)$ the same holds after subtracting its neutral part, which is $-\ell_n(A)$ since $R(z_i)=-A(z_i)$. Therefore

~~~math
       E(A)\le C\left(\sum_{n\lt N}|y_n-y'_n|^2+N\xi^2\right)
                           \le C'(W+1).
~~~

The ratio in (6) is at least

~~~math
     \frac{(2/(3d))\ln M-O(\ln N)}{C''(W+1)}\ge c_\theta t
~~~

for sufficiently large $N$ at fixed $t$. The term $\Delta N/2$ handles the case of small $W$. Letting $t$ increase proves necessity.

There is also a direct way to use a family of different polynomials. Suppose $M\ge2$ polynomials $A$ are distinct modulo $F$, with degrees at most $L$, coefficient norms at most $U$, $E(A)\le E$ and $\epsilon(A)\le\epsilon$ where $L\epsilon^2\le1$. Pigeonholing their values at the $k$ neutral pairs in $2k$ real dimensions gives a difference $Q$ with

~~~math
   0<\epsilon(Q)\le C\epsilon M^{-1/(2k)},\qquad
   B(Q)\le 1+L+\ln(1+2U),\qquad E(Q)\le C(E+1).
~~~

For the energy bound move the cut for subtracting the neutral part of each input from its own degree to $L$. This changes the sequence by a vector of norm $O(\sqrt L\epsilon)$. The same applies to the difference, whose degree might be lower. Between these changes the subtraction is linear. Thus many different words can improve the approximation, at a cost determined by the number of independent real coordinates to be matched.

## Amplification with one neutral pair

Assume now $k=1$ and write $z=z_1$. For any positive integer $m$ the polynomial $A'=(1-X^m)A$ has degree $L+m$. Write $S_m r$ for $r_{n-m}$ as a sequence in $n$. By the formula for the neutral part,

~~~math
    r_n(A')=r_n(A)-r_{n-m}(A)+\mathbf1_{L\lt n\le L+m}\ell_n(A).
                                                                         \tag{7}
~~~

This identity allows overlapping copies. We will choose $m$ so that the squared norm of the difference in (7) costs essentially twice the old energy.

Fix $R_j=(j+2)^2$ for $j\ge0$ and a sufficiently large constant $C_3$. Choose $b_0$ large and define

~~~math
          b_{j+1}=3b_j-\ln(C_3 R_j^2).
~~~

Then $c_4 3^j\le b_j\le b_0 3^j$, by convergence of $\sum_{j\ge0}3^{-j-1}\ln(C_3 R_j^2)$. Start with $A_0=1-X^{m_0}$ with $0<|1-z^{m_0}|\le e^{-b_0}$, possible by the pigeonhole principle since $z$ is not a root of unity.

Given $A_j$ with $0<|A_j(z)|\le e^{-b_j}$, choose by the same principle an integer $h$ with

~~~math
      1\le h\le e^{2b_j}/R_j,\qquad
                    |1-z^h|\le C R_j e^{-2b_j}.
~~~

Use the integer part of the upper bound for the number of equal arcs in the pigeonhole argument. Among $m=h,2h,\ldots,R_j h$ there is a choice with

~~~math
            \langle r,S_m r\rangle\ge-E(A_j)/R_j,
                              \qquad r=r(A_j).
~~~

Indeed expand the nonnegative squared norm of $\sum_{l=0}^{R_j} S_{lh}r$. If all the indicated correlations were smaller, the off-diagonal terms would sum to less than $-(R_j+1)E(A_j)$.

Take $A_{j+1}=(1-X^m)A_j$. The estimate $|1-z^m|\le R_j|1-z^h|$ gives $0<|A_{j+1}(z)|\le e^{-b_{j+1}}$ on choosing $C_3$ large enough. Since $m\le e^{2b_j}$, (7) and the correlation bound give

~~~math
          \sqrt{E(A_{j+1})}
              \le \sqrt{2(1+1/R_j)}\sqrt{E(A_j)}+C.
~~~

Dividing by $2^{(j+1)/2}$ and using $\sum_j 1/R_j<\infty$ yields $E(A_j)\le C 2^j$. Also $`\|A_j\|_1\le 2^{j+1}`$ and $\deg A_j\le m_0+\sum_{l<j}e^{2b_l}$. Thus

~~~math
     \ln B(A_j)\le (2/3+o(1))b_j,\qquad
     \frac{b_j}{1+E(A_j)}\ge c(3/2)^j.
~~~

This proves (6). For the quantitative version take $D=\lceil e^{b_j}\rceil$ in (5) for large $j$. The numerator is at least $b_j/4-Ct2^j$. Take the first sufficiently large $j$ with $(3/2)^j\ge C_5(1+t)$ for a large fixed $C_5$. The numerator is at least $b_j/8$ and $b_j\le C(1+t)^{1/\gamma}$. This proves the lower bound of (1).

With $k$ neutral pairs, simultaneous pigeonholing with the same bound on $h$ gives only $|1-z_i^h|\ll (R_j e^{-2b_j})^{1/k}$. Thus this recursion replaces the factor three by $1+2/k$, while retaining the factor two in the energy estimate. At $k=2$ these factors coincide. For $k>2$ their order reverses. The equivalence with (6) holds in those degrees, but this construction does not decide it.
