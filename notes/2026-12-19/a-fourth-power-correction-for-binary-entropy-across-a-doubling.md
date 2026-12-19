# A fourth power correction for binary entropy across a doubling

For a list of real columns, the entropy gained by adding one more binary digit is bounded below by the increase in half the log Gram determinant, with a correction from fourth powers of the entries of a projection. The correction telescopes. Repeating the list turns the same lower bound into a sharp upper bound on the initial entropy. The error in this upper bound is small **relative to the correction**, uniformly in the rank and the number of columns.

At a slow multiplier we can also charge the accumulated squared errors of explicit cubic predictions, computed against the actual conditional biases in the prime field. This gives an upper bound on the [loss in log count at doubling](an-abel-bound-using-only-the-word-and-its-double.md#two-counts). The bound retains the difference between log support and entropy at the first width.

## Finite lists

Let $v_i$ be columns in $\mathbb R^d$, let $X_i$ be independent fair signs, and use natural logs. Define

~~~math
 \begin{aligned}
 Y_j&=\sum_{i\le j}v_i X_i,\qquad h_j=\mathsf H(Y_j),
       \qquad G_j=\sum_{i\le j}v_i v_i^{\mathsf T},
 \\ D_j&=\tfrac12\ln\det G_j,\qquad
 P^{(j)}_{ir}=v_i^{\mathsf T}G_j^{-1}v_r,\qquad
 B_j=\sum_{i,r\le j}(P^{(j)}_{ir})^4 .
 \end{aligned}
~~~

Use the second line only at full rank. The entropy is unchanged for ordinary bits. The matrix $P^{(j)}$ projects orthogonally onto the row space. In calculations at a single $j$, write

~~~math
 P=P^{(j)},\quad \delta_j=\max_i P_{ii},\quad
 a_i=P_{ij},\quad \ell=P_{jj},\quad C_j=\sum_i a_i^4,\quad
 T_j=\sum_{i,r}a_i a_r P_{ir}^3 .
~~~

Writing $p_i=P e_i$ shows that $T_j$ is the squared norm of $\sum_i a_i p_i^{\otimes3}$. Both $C_j$ and $T_j$ are at most $\delta_j^2\ell$. Indeed $\sum_i a_i^2=\ell$ and the absolute row sums of the matrix with entries $P_{ir}^3$ are at most $\delta_j^2$. Similarly $B_j\le d\delta_j^2$.

Put $`L_i=(PX)_i`$, and use the following prediction, which depends only on $Y_j$,

~~~math
 W=\sum_i a_i(L_i^3-3P_{ii}L_i),\qquad
 \xi_j=(1+\ell)L_j+W/3,\qquad b_j=\tanh\xi_j .
~~~

**Theorem.** If $G_m$ is positive definite and $\delta_j\le\delta\le 1/10$ for $m\lt j\le N$, then, with an absolute $c$,

~~~math
 \begin{aligned}
 h_N-h_m\ &\ge D_N-D_m+\frac{B_m-B_N}{12}
    +\frac12\sum_{j=m+1}^N
         \mathbb E\big(\mathbb E[X_j\mid Y_j]-b_j\big)^2
 \\ &\hspace{25mm} -c\sum_{j=m+1}^N\delta_j(C_j+T_j).
 \end{aligned}                                                        \tag{1}
~~~

Thus the error is at most $O(\delta^3(D_N-D_m))$. This complements the [finite Gram comparison](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md), which gives another error useful on very long intervals.

**One width.** If the columns through $m$ have integer entries, span $\mathbb R^d$ and $\delta_m\le 1/10$, then

~~~math
 \boxed{\displaystyle
 h_m\le D_m+\frac d2\ln(\pi\mathrm e/2)
                   -\frac{B_m}{12}+O(\delta_m B_m).}                \tag{2}
~~~

For $m$ copies of the scalar $1$, $B_m=m^{-2}$ and $\delta_m=m^{-1}$. The coefficient $1/12$ is attained asymptotically. Indeed, put $Z=m^{-1}\sum_{i\le m}X_i$. Stirling's formula on $|Z|\le 1/2$ gives

~~~math
 \begin{aligned}
 h_m=\tfrac12\ln(\pi m/2)
 &+m\mathbb E[Z^2/2+Z^4/12+Z^6/30]
 \\ &-\mathbb E[Z^2/2+Z^4/4]+\frac{3+4\mathbb E Z^2}{12m}
          +O(m^{-3}) .
 \end{aligned}
~~~

The complementary tail is exponentially small by the exponential moment bound $\mathbb E e^{t m Z}\le e^{mt^2/2}$, and the negative log probability is at most $m\ln2$. Here $\mathbb E Z^2=1/m$, $\mathbb E Z^4=3/m^2-2/m^3$, $\mathbb E Z^6=15/m^3+O(m^{-4})$ and $\mathbb E Z^8=O(m^{-4})$ by counting even multiplicities. Substitution gives $h_m=\tfrac12\ln(\pi\mathrm e m/2)-1/(12m^2)+O(m^{-3})$.

## A cubic prediction at a finite endpoint

We extend the [cubic prediction argument](../2026-12-18/the-quadratic-coefficient-from-all-cubic-predictors.md#linear-predictions-in-an-infinite-sequence) to a varying projection. In this section abbreviate $C=C_j$, $T=T_j$, $q=\delta_j$, $L=L_j$, $\xi=\xi_j$ and $`E_*=q(C+T)`$. In particular $`\ell^5\le E_*`$ since $C\ge\ell^4$.

Independence gives $h_j-h_{j-1}=\mathsf I(X_j;Y_j)$. For a sign of conditional mean $u$, its relative entropy against a fair sign is at least

~~~math
                 u\xi-\ln\cosh\xi+\tfrac12(u-\tanh\xi)^2 .
~~~

Indeed the first two terms give its tangent at $\tanh\xi$ and the second derivative is $1/(1-u^2)\ge1$ in the interior. Take $u=\mathbb E[X_j\mid Y_j]$ and average. We will show

~~~math
 \mathbb E[X_j\xi-\ln\cosh\xi]\ge
       -\tfrac12\ln(1-\ell)+T/3-C/6+\ell^4/12-O(E_*).                \tag{3}
~~~

### Sign moments

For a symmetric order-three tensor $A$ put

~~~math
 \Psi(A)=\sum_{r,s,t\ {\rm distinct}} A_{rst}X_r X_s X_t
                               -2\sum_i A_{iii}X_i .
~~~

Then $`\Psi(v^{\otimes3})=(v\cdot X)^3-3\|v\|^2(v\cdot X)`$, so $W=\Psi(K)$ for $K=\sum_i a_i p_i^{\otimes3}$. Products of signs at distinct subsets are orthogonal. The formulas for $W$ give

~~~math
 \begin{aligned}
 \mathbb E X_j W&=-2C,\qquad \mathbb E LW=-2T,\qquad
 \mathbb E W^2\le 6T,
 \\ \mathbb E L^3 W&=6C+O(E_*),\qquad \mathbb E L^5 W=O(E_*).
 \end{aligned}                                                       \tag{4}
~~~

For the second line, $\mathbb E\Psi(A)\Psi(K)$ equals six times the inner product on distinct tuples plus four times the inner product on the full diagonal. For $A=p_j^{\otimes3}$ the full inner product $\langle A,K\rangle$ is $C$. On any specified equality of two indices the squared mass of $A$ is $\ell C$, and that of $K$ is at most $qT$. For the latter, fix the other two indices and use that a vector in the range of $P$ has each squared coordinate at most $q$ times its squared norm. Cauchy gives the asserted error, including the linear term $3\ell\mathbb E LW$.

To see the fifth moment estimate, take $5!$ times the coefficient of $z^5$ in

~~~math
       \exp(zL-z^2\ell/2)=\prod_i\exp(za_i X_i-z^2 a_i^2/2).
~~~

On the left this is $L^5-10\ell L^3+15\ell^2 L$. On the right the distinct five-index part is orthogonal to $W$. The order-two coefficient of each factor vanishes. The remaining patterns $3+1+1$, $4+1$ and $5$ have combined $L^2$ norm at most

~~~math
 O\left(\ell\left(\sum_i a_i^6\right)^{1/2}
           +C\sqrt\ell+\left(\sum_i a_i^{10}\right)^{1/2}\right)
          =O(q\sqrt C).
~~~

Indeed the triple products have boundedly many orderings per subset, the order-four factor is deterministic and the order-five factors are linear in the signs. Pair with $W$ and use the earlier estimates.

We also have $`\|W\|_{10}\ll\sqrt T`$. Here is an elementary argument. A linear combination of signs has tenth norm at most an absolute constant times the coefficient two-norm, by expanding even moments and comparing with independent standard Gaussians. For the distinct triple sum in $\Psi(K)$, color all sites independently with three equally likely colors. Restrict the three slots in order to colors one, two and three. Averaging this sum over the colors recovers $1/27$ times the original sum. For fixed colors apply the linear inequality successively to each color, using the triangle inequality in fifth norm for each sum of squares. This gives a bound by a constant times the tensor norm. The diagonal term is linear.

### The fourth-order cancellation

Taylor expansion at zero and polynomial domination for $|x|\ge1$ give the global bound

~~~math
 \ln\cosh x\le x^2/2-x^4/12+x^6/45-17x^8/2520+O(x^{10}).
~~~

We have $\mathbb E L^2=\mathbb E X_jL=\ell$, $\mathbb E L^4=3\ell^2-2C$, $\mathbb E L^6\le15\ell^3$ and $\mathbb E L^8=105\ell^4+O(\ell^2 C)$. In the eighth moment the difference from the Gaussian expansion requires a block of at least four equal indices, giving the indicated bound. Put $b=1+\ell$. From (4),

~~~math
 \begin{aligned}
 \mathbb E[X_j\xi-\xi^2/2]
       &\ge \ell/2-\ell^3/2+T/3-2C/3-O(E_*),
 \\ \mathbb E\xi^4
       &\ge b^4(3\ell^2-2C)+8b^3 C-O(E_*),
 \\ \mathbb E\xi^6&\le 15 b^6\ell^3+O(E_*),
 \\ \mathbb E\xi^8&\ge 105\ell^4-O(E_*),\qquad
 \mathbb E\xi^{10}=O(E_*).
 \end{aligned}
~~~

The fourth power uses convexity at $bL$. In the sixth power, the single $W$ term uses (4). Terms with two or more copies cost $O(\ell^2 T)$ by Hölder and $T\le q^2\ell$. In the eighth power the single $W$ term costs $`O(\ell^{7/2}\sqrt T)=O(E_*)`$ since $C\ge\ell^4$, and higher terms cost $O(\ell^3 T)$. The tenth norm estimate gives the last claim. Summing shows that the pure powers through order four contribute

~~~math
       \ell/2+\ell^2/4+\ell^3/6+
                 (3/2-2+17/24)\ell^4
             =-\tfrac12\ln(1-\ell)+\ell^4/12+O(\ell^5).
~~~

The other terms give $T/3-C/6$ up to $`O(E_*)`$, proving (3).

## Telescoping the correction

The determinant lemma gives $D_j-D_{j-1}=-\tfrac12\ln(1-\ell)$. On the previous indices,

~~~math
         P^{(j-1)}_{ir}=P_{ir}+a_i a_r/(1-\ell).
~~~

Expanding fourth powers yields

~~~math
                B_j-B_{j-1}=2C-\ell^4-4T+O(E_*).                     \tag{5}
~~~

Indeed the removed row and column cost $2C-\ell^4$. Restricting the sum for $T$ to old indices changes it by $O(\ell C)$, and replacing the denominator by one costs $O(\ell T)$. The quadratic term is bounded by a constant times $\sum_{ir} P_{ir}^2 a_i^2 a_r^2\le q C$ using $2a_i^2 a_r^2\le a_i^4+a_r^4$. The fourth order term costs $O(C^2)$ and the cubic term is bounded by the other two. Combining (5) and (3) proves (1).

## Repeating a list

To prove (2), write $G=G_m$, $B=B_m$. Append independent copies of the entire list, permuting each appended list uniformly at random. After $k$ complete lists the Gram matrix is $kG$ and the fourth power sum is $B/k^2$. Within the next list the maximum diagonal is at most $\delta_m/k$.

We claim that over this next list

~~~math
         \mathbb E_{\rm order}\sum_j(C_j+T_j)\ll B/k^2.               \tag{6}
~~~

For a sublist $A$ and a positive definite matrix $M$ use

~~~math
  B(A,M)=\sum_{i,r\in A}(v_i^{\mathsf T}M^{-1}v_r)^4
        =\left\|\sum_{i\in A}(M^{-1/2}v_i)^{\otimes4}\right\|^2.
~~~

This decreases under increasing $M$ in positive semidefinite order, by applying the corresponding contraction in all four slots. The analogous cross sum for two sublists is an inner product. After $s$ sites in the new list, condition on the set $A$ of these sites. The last is uniform in $A$. Writing $J$ for all indices so far, we have

~~~math
    \mathbb E_{\rm order}(C_j\mid A)
       \le s^{-1}\sqrt{B(A,kG)B(J,kG)} .
~~~

Now $B(J,kG)\le (k+1)^2 B/k^4$, while $\mathbb E_{\rm order} B(A,kG)\le (s/m)B/k^4$ since any fixed pair of sites is included with probability at most $s/m$. Sum over $1\le s\le m$ to obtain $\mathbb E_{\rm order}\sum_j C_j\ll B/k^3$. For $T_j$ use convexity in the old fourth powers before (5). Their increase is at least the linear term, so

~~~math
      B_j-B_{j-1}\le 2C_j-4(T_j-2\ell C_j)/(1-\ell)
                     \le 3 C_j-4 T_j .
~~~

Here the omitted row and column in the sum for $T_j$ cost at most $2\ell C_j$. Summing proves (6).

Apply (1) through $K$ lists, drop the squared errors and average. The total remainder is $O(\delta_m B)$ since $\sum k^{-3}$ converges. To bound the final entropy from above, write the reading with bits and add independent uniform noise in the unit cube. The translates have disjoint interiors, so the differential entropy equals the discrete entropy. Gaussian maximal entropy at covariance $KG/4+I/12$ gives

~~~math
        h_{Km}\le D_{Km}+\tfrac d2\ln(\pi\mathrm e/2)+o(1)
                    \qquad(K\to\infty).
~~~

Taking the limit proves (2).

## A slow multiplier and the ordinary doubling loss

Take an odd prime $p$ with at least $n$ bits and $y$ of order at least $n$ in its multiplicative group. Use $Y_j(y)=\sum_{i=1}^j X_i y^{i-1}$, its entropy $h_j(y)$ and log support $S_j(y)$. Since $p$ is odd these agree with ordinary bit statistics. Put

~~~math
   u=S_n(y)/n,\qquad Q_n(y)=2S_n(y)-S_{2n}(y),\qquad
   A_n=S_n(y)-h_n(y).
~~~

For small $u$ take the [weighted lift](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with parameter $\lceil(\ln2)/u\rceil-1$. Use the columns of $1,\beta,\ldots,\beta^{2n-1}$ in the power basis of the lifted unit of degree $d$. Keep $Y_j,h_j$ without arguments for these integer columns, and form all the matrices and predictors above on this list. Define

~~~math
     R_n=\sum_{j=n+1}^{2n}\mathbb E
              \big(\mathbb E[X_j\mid Y_j(y)]-b_j\big)^2.
~~~

Both terms inside the square use the same random signs. Then

~~~math
 \boxed{\begin{aligned}
 Q_n(y)+\frac{1-u}{2}R_n
   &\le 2A_n+2D_n-D_{2n}+\frac d2\ln(\pi\mathrm e/2)
   \\ &\hspace{9mm}-\frac{2B_n-B_{2n}}{12}+O(nu^4).
 \end{aligned}}                                                       \tag{7}
~~~

In particular the correction has a fixed sign. In the decomposition into halves, $P^{(2n)}$ projects onto a subspace of the range of $`P_0=\mathop{\mathrm{diag}}(P^{(n)},P^{(n)})`$ since the second half differs from the first by an invertible linear map. The difference $P_0-P^{(2n)}$ is a rank $d$ projection. Expanding $P_0$ in these two projections, all mixed products of entries have nonnegative sum by the Schur product theorem, or by writing their sum as a squared tensor norm. Consequently

~~~math
   2B_n-B_{2n}\ge
       \sum_{i,r}\big((P_0-P^{(2n)})_{ir}\big)^4
                              \ge d^4/(2n)^3
~~~

by the diagonal and Jensen's inequality. The error in (7) can exceed this last lower bound.

To prove (7), the lift gives $d=o(n)$ and $0\le h_j-h_j(y)\le\eta$ for all $j\le 2n$, where $\eta\ll n\exp(-c\ln(1/u)/u)$ for an absolute $c>0$. Indeed reduction is a function of the integer reading, and the log number of distinct integer readings in each fiber is at most $\eta$.

We claim $\delta_j\ll u$ for $n\le j\le2n$. Every site is an endpoint of a consecutive sublist of length $w=\lceil n/2\rceil$ there. On the sublist its leverage is the squared norm of the linear projection of its sign onto the span of the coordinates of the reading, in the space of square integrable random variables. This is at most twice the mutual information of that sign with the reading, by the sign inequality at $\xi=0$. The endpoint mutual information equals $h_w-h_{w-1}$ at either end, because consecutive sublists are invertible linear images of one another. These increments decrease by data processing, keeping the left endpoint and adding an independent digit. Hence $h_w-h_{w-1}\le h_w/w\le (nu+\eta)/w$. Adding back the other columns decreases leverage by inverse order. This proves the claim.

For $U_j=\mathbb E[X_j\mid Y_j]$ and $`U'_j=\mathbb E[X_j\mid Y_j(y)]`$, the same sign inequality, now with tangent at $`U'_j`$, gives

~~~math
 \tfrac12\mathbb E(U_j-U'_j)^2\le
     (h_j-h_{j-1})-(h_j(y)-h_{j-1}(y)).
~~~

When $`|U'_j|=1`$ the two means already coincide in that fiber. The sum of the right sides across the doubling is at most $\eta$, so the squared error sum in (1) is at least $(1-u)R_n-2\eta/u$ by the elementary inequality for the square of a difference.

Finally $Q_n(y)\le 2A_n+2h_n-h_{2n}+\eta$. In $2h_n-h_{2n}=h_n-(h_{2n}-h_n)$ apply (2) to the first term and (1) to the increment. Their combined error including the transfer is

~~~math
 O\left(u\left(B_n+\sum_{j=n+1}^{2n}C_j\right)+\eta/u\right)
                                                            =O(nu^4),
~~~

by the convexity estimate used for (6), $B_n\le d\delta_n^2$ and $C_j\le\delta_j^3$. This proves (7).

This controls the entropy contribution to the ordinary loss using the actual moving projections. It leaves open a summable bound on the relative ordinary loss at near-minimizers. In particular, (7) alone gives no such bound on the support excess $A_n$ or the determinant difference.
