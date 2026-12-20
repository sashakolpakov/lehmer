# Two subset counts after arbitrary deletions and a Tauberian bound

At each degree $D$, choose **any** $2D$ positions among $3D$ consecutive ones. We can test uniform exponential growth using only the sizes of two subset sum sets on these positions, after one ordinary collision. The test asks how much larger the logarithmic loss is at double depth than twice the loss at the original depth. It works even if the positions are chosen adversarially and change at every degree.

With $k\le\sqrt D$ deletions from $2D+k$ positions, the same counts recover the weighted sum of the decreases of the degree minima with error $O(X^{-1/2})$. This transfers a Tauberian test to these counts. The required upper bound on the weighted sum remains open.

## Finite tests

Use the [prime sizes and early collision](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#two-lists-in-a-prime-cycle). Thus for each sufficiently large $D$ set

~~~math
    L=\lceil\log_2(2D)\rceil,\quad w=8DL,\quad
    q=\min\{v>D^2:v\text{ prime}\},\quad N=32qDL .
~~~

Take an $N$-bit prime $p$ and an element $x$ of order at least $N$ such that two different subsets of $1,x,\ldots,x^{w-1}$ have the same sum. Fix $0\le k\le D$ and any set $E$ of $s=2D$ integers from $0$ through $s+k-1$. Set $A=q\ln2$. For $j=1,2$ let

~~~math
 \begin{aligned}
    S_j&=\#\left\{\text{distinct subset sums of }
          (2^u x^{qe})_{e\in E,\ 0\le u\lt jq}\right\},
    \\ F_j&=jsA-\ln S_j,\qquad G=F_2-F_1 .
 \end{aligned}
~~~

Restrict to inputs with

~~~math
           G\ge (D-\lfloor 3k/4\rfloor-1/2)A.                       \tag{1}
~~~

Let $U_D(E,k)$ be the minimum over these inputs of

~~~math
        U=(\ln2)\frac{F_2-2F_1}{F_2-F_1}
          =(\ln2)\frac{\ln(S_1^2/S_2)}{\ln(2^{sq}S_1/S_2)} .         \tag{2}
~~~

Splitting a digit into two blocks gives $S_2\le S_1^2$, so the numerator is nonnegative. All tests use integer counts. The admissibility inequality can be checked by squaring and clearing powers of two.

**Theorem.** Write $h_d$ for the least log Mahler measure among nontorsion algebraic units of degree at most $d$. The minimum in (2) exists for every sufficiently large $D$. Uniformly over the positions,

~~~math
 \boxed{\displaystyle
      h_{D+k+\lfloor3k/4\rfloor}-O\left(\frac{\ln D}{q}\right)
        \ \le\ U_D(E,k)\ \le
          \ \left(1+\frac{k}{D}\right)h_D+O\left(\frac{D}{q}\right).}   \tag{3}
~~~

In particular, for **any one rule** for choosing $k,E$ at each degree, uniform exponential growth is equivalent to the following inequality for some fixed $\delta>0$ and all sufficiently large $D$ at every eligible input satisfying (1).

~~~math
                \boxed{\displaystyle S_2\le S_1^2
                     \left(\frac{S_1}{2^{sq}}\right)^\delta .}        \tag{4}
~~~

Indeed (4) says $F_2\ge(2+\delta)F_1$, or $U\ge(\ln2)\delta/(1+\delta)$. Use (3) and the [equivalence for degree minima](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#two-lists-in-a-prime-cycle). The quantifier over the rule allows one to choose particularly structured sets of positions. The proof of sufficiency even allows proving (4) only along an unbounded sequence of degrees, by monotonicity of $h_D$.

## A uniform comparison of two boxes

The [exact asymptotic slopes](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md) are for fixed positions as the stride grows. Here we need estimates at the prescribed stride while the number of positions grows.

Put $M=2^q$, $B_j=M^j-1$ and

~~~math
          \Lambda=\left\{v\in\mathbb Z^E:
                         \sum_{e\in E} v_e x^{qe}=0\bmod p\right\}.
~~~

Let $R_j$ count lattice points in the closed maximum norm box of radius $B_j$, and $b_j$ be the dimension of their real span. Then

~~~math
 \begin{aligned}
        \ln R_j-s\ln 3 &\le F_j\le\ln R_j,
        \\ b_1 A-O(s\ln(2s))&\le G\le b_2 A+O(s).
 \end{aligned} \tag{5}
~~~

Each fiber has at most $R_j$ members by subtraction. Adding the $R_j$ points to a representative of each sum gives disjoint translates inside a box with at most $(3M^j)^s$ integer points. This proves the first line.

For the upper estimate on $G$, take a maximal subset of the larger lattice box with pairwise distances greater than $B_1$. In its $b_2$-dimensional span, comparison of volumes of disjoint balls of radius $B_1/2$ bounds its size by $(1+2B_2/B_1)^{b_2}$. Balls of radius $B_1$ around these points cover the larger lattice box, each accounting for at most $R_1$ points. Use $B_2/B_1=M+1$.

For the lower estimate take $b_1$ independent vectors in the first lattice box. In their real span every point is within $b_1B_1/2$ of their lattice, by rounding. In the ball of radius $B_2/2$ in that span choose a maximal set with pairwise distances greater than $(b_1+3)B_1$. By the covering property it contains at least

~~~math
                    \left(\frac{B_2}{2(b_1+3)B_1}\right)^{b_1}
~~~

points. Round the centers to the lattice. They are still more than $2B_1$ apart and each translate of the first lattice box lies inside the second. Multiplication by $R_1$ gives the lower estimate in (5). The zero-dimensional case uses one translate.

If every nonzero point in the first box has norm at least $\lambda$, the same disjoint-ball argument also gives

~~~math
                      F_1\le b_1\ln(1+2B_1/\lambda).                 \tag{6}
~~~

## The lower estimate and the degree cutoff

Choose an irreducible factor of an early signed difference vanishing at $x$ modulo $p$, after removing initial powers and normalizing. As in the [one-stride proof](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#the-lower-estimate-at-each-prime), it gives a nontorsion algebraic unit $\beta$ of degree $d<w$ and log measure $H\le\frac12\ln w$. The prime $q>d+1$ preserves the degree, so the minimal polynomial $P_q$ of $\beta^q$ has degree $d$ and log measure $qH$.

Every vector in the second lattice box gives an integer polynomial $C(T)$ supported on $E$ divisible by $P_q$. Indeed, otherwise $C(\beta^q)$ has absolute norm a nonzero multiple of $p$ and its log is at most

~~~math
             d(\ln s+2A)+(s+k-1)qH
             \le 8DL(\ln s+2A)+\tfrac32Dq\ln w
             <(N-1)\ln2
~~~

for large $D$. Consequently $b_2\le\max(0,s+k-d)$. From (1) and (5), using $s=o(q)$ and integrality,

~~~math
              b_2\ge D-\lfloor3k/4\rfloor,
              \qquad d\le D+k+\lfloor3k/4\rfloor.                    \tag{7}
~~~

Set $`h_*=h_{D+k+\lfloor3k/4\rfloor}`$. Every nonzero vector in the first lattice box has norm at least $`\exp(qh_*)/\sqrt s`$ by multiplicativity of Mahler measure, Jensen and Parseval. As $`h_*<\ln2`$ with an absolute margin, equations (5) and (6) give

~~~math
       F_1\le b_1(A-qh_*+O(\ln s))
            \le (1-h_*/\ln2)G+O(s\ln(2s)).
~~~

Since (1) gives $G\gg Dq$, this proves the lower estimate of (3).

## Realizing the upper estimate at every choice of positions

Take $\beta$ attaining $H=h_D$ with degree $d\le D$. We use the elementary strict inequality

~~~math
                    H\le\ln(4/3)<(3/7)\ln2 .
~~~

Indeed $T^3-T-1$ is an irreducible unit polynomial, with one real root between $1$ and $4/3$ and two complex conjugates of modulus less than one. Use any of the [degree-one reductions with the early collision](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#realizing-the-bound). The norm estimate above applies directly to this $\beta$. The lift of the second lattice box lies in the vector space of multiples $P_q V$ of degree below $s+k$ with zeros at the $k$ missing positions.

There are $g=s+k-d$ coefficients of $V$. Let $\rho\le k$ be the rank of the linear map from those coefficients to the missing entries of $P_q V$, and put $b=g-\rho\ge s-d\ge D$. Thus $b_2\le b$. The coefficients of $P_q$ have magnitude at most $2^d\exp(qH)$. Use quotient digits from zero through

~~~math
           J=\left\lfloor\frac{B_1}{(d+1)2^d\exp(qH)}\right\rfloor,
           \qquad \ln(J+1)\ge A-qH-O(D).
~~~

The missing entries are determined by $\rho$ selected ones, each of magnitude at most $B_1$. Thus some fiber contains at least

~~~math
                    (J+1)^g/(2M)^\rho                               \tag{8}
~~~

quotient vectors. Subtract a fixed member from the whole fiber. Coefficient differences of the quotients have magnitude at most $J$, so multiplication by $P_q$ gives that many distinct elements of the first lattice box. These elements span dimension at most $b_1$. Since multiplication by $P_q$ is injective, the original fiber has affine dimension at most $b_1$. Projection onto independent coordinates bounds its size by $(J+1)^{b_1}$. Comparing with (8),

~~~math
           b_1\ge g-\rho\frac{\ln(2M)}{\ln(J+1)}
                      \ge g-\tfrac74\rho
                      \ge D-\tfrac34 k .
~~~

Here $H<(3/7)\ln2$ with a fixed margin. Integrality and the lower bound in (5) prove (1) for large $D$.

Finally (5) and (8) imply

~~~math
             F_1\ge bA-gqH-O(gD),\qquad G\le bA+O(s).
~~~

The lower bound for $F_1$ is positive for large $D$, since $g/b\le 2$ and $H<(3/7)\ln2$. Insert it and the upper bound for $G$ into $U=(\ln2)(1-F_1/G)$. This gives

~~~math
        U\le (g/b)H+O(D/q)
           \le (1+k/D)h_D+O(D/q).
~~~

This completes (3).

## Choosing the linear combinations after seeing the multiplier

The estimates admit a stronger quantifier. Instead of selecting $s$ positions from $s+k$, take **any** $s$ linearly independent integer polynomials $L_i$ of degree less than $s+k$, all coefficients of magnitude at most $e^{D/100}$. Independence is over $\mathbb Q$. In $S_j$ use the list

~~~math
                  (2^u L_i(x^q))_{1\le i\le s,\ 0\le u\lt jq}.
~~~

The choice may depend on $p,x$. Under the same restriction (1) the minimum in (2) satisfies (3) with lower error $O(D/q)$. In particular the following **existence statement** is equivalent to uniform growth. Fix $k=D$. For some $\delta>0$ and every sufficiently large $D$, at every pair $p,x$ satisfying the early conditions there is at least one such choice for which either (1) fails or (4) holds.

For the lower bound let the columns of $C$ be the coefficient vectors of the $L_i$ and let $P$ be the matrix for multiplication by $P_q$ on quotient vectors of length $g=s+k-d$ when this is positive. Replace the polynomial attached to a relation $v$ by the polynomial with coefficient vector $Cv$. This map is injective. The norm bound for lifting gains at most $d(\ln(s+k)+D/100)$ in the log, within its margin. The bound on $b_2$ and (7) therefore persist. Jensen and Parseval now give

~~~math
                \|v\|_\infty\ge
                \frac{e^{qh_*}}{\sqrt{s+k}\,s e^{D/100}}
~~~

for a nonzero vector in the first box. This changes the lower error in (3) to $O(D/q)$ in this generality. The original smaller error holds when the coefficients are bounded by a fixed power of $D$.

For the upper bound take the **same** reduction of the same minimizing unit for every choice of the $L_i$. Let $s+\rho$ be the rank of the concatenated matrix $[C\ P]$. Then $0\le\rho\le k$, and $b=g-\rho$ is the dimension of pairs satisfying $Cv=Pu$. Both projections of this solution space are injective. In particular $b_2\le b$ as in the original proof.

Take all pairs $v,u$ with $v$ in the $s$-dimensional digit box from zero through $M-1$ and $u$ in the $g$-dimensional quotient box from zero through $J$. The vector $Cv-Pu$ is determined by $s+\rho$ coordinate readings, each with at most $M(2s e^{D/100}+3)$ possibilities. Some fiber has log size at least

~~~math
   g\ln(J+1)-\rho A-(s+\rho)\ln(2s e^{D/100}+3).
~~~

Subtract a member of that fiber. The resulting $v$ differences belong to the first lattice box for the new list, and are all distinct. The corresponding quotient vectors are also distinct, and have span of dimension at most $b_1$. Projection as in (8) gives

~~~math
  b_1\ge g-\rho\frac{A}{\ln(J+1)}
            -\frac{(s+\rho)\ln(2s e^{D/100}+3)}{\ln(J+1)}
       >D-\tfrac34 k-\tfrac14 .
~~~

Indeed the last fraction has upper limit at most $3/(100(\ln2-\ln(4/3)))<1/4$ since $q>D^2$. The fractional parts of $3k/4$ are at most $3/4$, so integrality still gives $b_1\ge D-\lfloor3k/4\rfloor$. Also the same fiber gives $F_1\ge bA-gqH-O(gD)$, proving the previous upper estimate.

Thus at a minimizing reduction **all** choices satisfy (1) and the upper estimate on $U$ simultaneously. If $h_D\to0$, no choice there can satisfy (4) for fixed $\delta>0$ and large $D$. Conversely a positive infimum makes every choice passing (1) satisfy (4) with a common $\delta$. This proves the existence formulation. It also shows that minimizing over $p,x$ after first maximizing $U$ over all these choices gives the same comparison with the larger lower error, provided we restrict to pairs satisfying (1) for every choice.

## The Abel estimate and its Tauberian consequence

Now choose any $k=k_D\le\sqrt D$ and allowed $E=E_D$ at each degree. Write $U_D=U_D(E_D,k_D)$, or use the preceding minimum of maxima, $h=\inf_D h_D$, and start at a sufficiently large absolute $D_0$. Put

~~~math
   K_X(v)=\frac vX e^{-v/X},\qquad
   W(X)=\sum_{D\ge D_0}K_X(D)(U_D-U_{D+1}).
~~~

Then

~~~math
   \boxed{\displaystyle
   W(X)=\sum_{D\ge D_0}K_X(D)(h_D-h_{D+1})+O(X^{-1/2}).}             \tag{9}
~~~

In particular, writing

~~~math
        f(X)=\frac{(\ln\ln X)^3}{(\ln X)^4},\qquad
        g_0(X)=\left(\frac{\ln\ln X}{\ln X}\right)^3 ,
~~~

we have both conclusions below.

* A strict bound $\limsup_{X\to\infty} W(X)/f(X)<27/4$ would prove uniform growth. The sum may be stopped at $\lceil X(\ln X)^2\rceil$.
* If $W(X)/f(X)$ tends to a finite limit $\nu$, then for each fixed $\lambda>1$,

~~~math
   \frac{U_D-U_{\lfloor\lambda D\rfloor}}{f(D)}\longrightarrow\nu\ln\lambda,
           \qquad
   \frac{U_D-h}{g_0(D)}\longrightarrow\nu/3 .                         \tag{10}
~~~

To prove (9), put $e_D=U_D-h_D$. On a dyadic block $Y\le D<2Y$, (3) and monotonicity give

~~~math
             |e_D|\le h_D-h_{D+\lceil3\sqrt Y\rceil}
                               +O(Y^{-1/2}).
~~~

Summing the first difference cancels all but $O(\sqrt Y)$ boundary terms of bounded size. Thus $\sum_{Y\le D<2Y}|e_D|\ll\sqrt Y$. In summation by parts the first endpoint contributes $O(1/X)$ and the other weights have differences $O(X^{-1}(1+Y/X)e^{-Y/X})$ on this block. Summing over dyadic $Y$ gives (9). The normalized Abel means $(1-z)\sum U_Dz^D$ and $(1-z)\sum h_Dz^D$ similarly differ by $O(\sqrt{1-z})$ as $z\uparrow1$.

Since the error in (9) is $o(f(X))$, the [positive-measure argument for intervals of degrees](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#a-tauberian-conclusion-for-actual-intervals-of-degrees) gives the stated strict sufficient bound and, under the limit hypothesis, both limits in (10) with $h_D$ replacing $U_D$. The omitted exponential tail costs $o(f(X))$ by boundedness. For the last transfer to individual indices, the block estimate by itself would be insufficient. For each fixed $\eta>0$, (3) gives for large $D$

~~~math
    |e_D|\le h_D-h_{\lfloor(1+\eta)D\rfloor}+O(D^{-1/2}).
~~~

Divide by $f(D)$ and take the upper limit to get at most $\nu\ln(1+\eta)$. Sending $\eta$ to zero gives $e_D=o(f(D))$, which proves (10) for the actual counts.

Equation (9) controls the error of replacing the arithmetic sequence by counts in finite groups. Bounding the remaining positive sum, or proving (4) for one choice of the sets, remains the unresolved step.
