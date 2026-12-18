# The two spectral tails at a minimum of binary shift volumes

We can discard **both** the eigenvalues away from one and a growing number of eigenvalues **closest** to one from a test for ordinary exponential growth. This uses an upper bound on the largest logarithmic contribution of any single principal angle. All the matrices can be obtained from labeled finite cyclic subset sums.

## Matrices and rates

Let $Q$ range over the monic minimal polynomials of nontorsion algebraic units. For $m\ge1$ write $A_m(Q)$ for the Gram matrix of the coefficient vectors of $Q,TQ,\ldots,T^{m-1}Q$. Put
~~~math
     d=\deg Q,\qquad D_Q(m)=\tfrac12\ln\det A_m(Q),\qquad
     L_Q(m)=D_Q(m)+d\ln 2 .
~~~
The additive degree cost makes the degree range finite at each fixed bound on the score. At $n=2^j$ choose any minimizer $Q_j$ of $L_Q(n)$, and put
~~~math
               d_j=\deg Q_j,\qquad a_j=L_{Q_j}(n)/n .
~~~
Each minimum exists. The Gram volumes increase since each Gram–Schmidt length is the norm of a monic polynomial and hence at least one. Thus any bound on $L_Q(n)$ bounds both $d$ and the coefficient norm of $Q$.

Split $A_{2n}(Q_j)$ into two equal blocks and whiten the diagonal blocks, meaning conjugate by the block diagonal with both entries $A_n(Q_j)^{-1/2}$. Write the result as
~~~math
       \begin{pmatrix}I&B_j\\ B_j^{\mathsf T}&I\end{pmatrix},
       \qquad
       \lambda_{j,1}\ge\cdots\ge\lambda_{j,n}\ge0
                    \quad\text{the eigenvalues of }B_j^{\mathsf T}B_j .
~~~
These are the squared cosines of the principal angles between the two spans of shifts. They are below one by positive definiteness. At most $d_j$ are nonzero since unnormalized cross terms use only the $d_j$ shared coordinates. Set
~~~math
      t_{j,i}=\tfrac12\ln\frac1{1-\lambda_{j,i}},\qquad
      G_j=\sum_i t_{j,i}=2D_{Q_j}(n)-D_{Q_j}(2n).                       \tag{1}
~~~
The identity follows by the Schur complement.

## The two convergent sums

For sufficiently large $j$ put
~~~math
       k_j=\left\lfloor\frac{\sqrt n}{j^{5/2}}\right\rfloor,\qquad
       R_j=\frac{a_j^{-1/3}}{\ln(1/a_j)},\qquad n=2^j.
~~~
We prove unconditionally that
~~~math
 \boxed{\displaystyle
   \sum_j\frac{\sum_{i\le k_j} t_{j,i}}{n a_j}<\infty,\qquad
   \sum_j\frac{\sum_i \min(t_{j,i},R_j)}{n a_j}<\infty .}              \tag{2}
~~~
Consequently put
~~~math
        b_j=\frac1{n a_j}\sum_{i>k_j} (t_{j,i}-R_j)_+ ,
        \qquad \mathcal B(z)=\sum_{j\ge j_0}b_j z^j.
~~~
The desired uniform exponential lower bound on ordinary binary subset sums of $1,x,\ldots,x^{m-1}$ at every sufficiently large prime $p$, $m=\lceil\log_2p\rceil$, $`\mathop{\mathrm{ord}}_p x\ge m`$, holds **if and only if** $\mathcal B(z)$ stays bounded as $z\uparrow1$. Thus the outstanding estimate concerns just the eigenvalues
~~~math
         i>k_j,\qquad \lambda_{j,i}>1-\exp(-2R_j).                    \tag{3}
~~~
In any counterexample $R_j\to\infty$. In particular even a bound of $k_j$ on the number above this threshold for all sufficiently large $j$ would prove the conjecture. There is no gap assumption in (2).

## Comparing consecutive minima

For fixed $Q$ the increments $r_i=D_Q(i)-D_Q(i-1)$ decrease, with $D_Q(0)=0$. Indeed $e^{r_i}$ minimizes $`\|QF\|_2`$ over monic $F$ of degree $i-1$, and multiplication by $T$ preserves norm. They are bounded below by $H_Q=\ln M(Q)$ by Jensen and Parseval. The [Gram and Vandermonde inequalities (2)](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) give
~~~math
  m H_Q\le D_Q(m)\le(m+d-1)H_Q+\tfrac d2\ln(m+d)
                               -\tfrac12\ln|\mathop{\mathrm{disc}}(Q)|.
~~~
Hence $a_j$ decreases to $\inf_Q H_Q$ by taking the infimum in either order. Positivity of this infimum is equivalent to the [ordinary subset assertion](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums). The degree-ten benchmark gives $a_j<0.17$ eventually, hence $d_j<n$. The [Dobrowolski lower bound](an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) gives
~~~math
                   a_j\gg(\ln j/j)^3.                                  \tag{4}
~~~

Write $g_Q(m)=2D_Q(m)-D_Q(2m)$. It increases with $m$ since $2r_{m+1}\ge r_{2m+1}+r_{2m+2}$. Testing $Q_j$ at the next width and testing $Q_{j+1}$ at the current one gives
~~~math
  G_j+d_j\ln2\le 2n(a_j-a_{j+1})
      \le g_{Q_{j+1}}(n)+d_{j+1}\ln2
      \le G_{j+1}+d_{j+1}\ln2 .                                      \tag{5}
~~~
Also $a_{j+1}\ge a_j/2$ by monotonicity of $L_Q$ in the width. With $\eta_j=(G_j+d_j\ln2)/(n a_j)$, this proves
~~~math
     \tfrac12\eta_j\le\ln(a_j/a_{j+1})\le 2\eta_{j+1},\qquad
     \sum_{j_0\le j\le J}\eta_j\ll\ln J.                               \tag{6}
~~~
The last step uses (4). In particular the full series in $\eta_j$ converges exactly in the positive-gap case.

## Discarding the bounded part of each logarithm

There is a stronger lower bound than the rank cost in (5),
~~~math
              G_j+d_j\ln2\gg d_j a_j^{-1/3}\ln(1/a_j).                 \tag{7}
~~~
It suffices to take $a=a_j$ small. Abbreviate $d=d_j$, $D=D_{Q_j}$ and $L=\ln(1/a)$. For $k\le n$,
~~~math
         G_j\ge D(k)-k r_{n+1}\ge D(k)-ka ,
~~~
by subtracting the sum of increments on $[n+1,2n]$ from the first $n$ increments. Take
~~~math
              k=\lfloor c d a^{-4/3} L\rfloor
~~~
for a sufficiently small fixed $c>0$. The [fourth-root determinant bound (2)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) at width $k$ gives
~~~math
           d+D(k)\gg c^{1/4} d a^{-1/3}L .
~~~
In particular $D(k)>2ka$ for this choice and small $a$. If $k>n$ then $D(k)/k\le D(n)/n\le a$, a contradiction. Hence $k\le n$, proving (7).

The rank bound and (7) give
~~~math
 \frac1{n a_j}\sum_i\min(t_{j,i},R_j)
        \le\frac{d_jR_j}{n a_j}\ll
                 \frac{\eta_j}{\ln^2(1/a_j)} .
~~~
This is summable by (6). Indeed for $u_j=\ln(1/a_j)$, $u_{j+1}-u_j\le\ln2$ and $u_j>1$, so $(u_{j+1}-u_j)/u_j^2\le2(1/u_j-1/u_{j+1})$. This proves the second bound of (2), and also $\sum_j d_j/(n a_j)<\infty$ since $R_j$ is bounded below by a positive constant.

## An upper bound on the largest contribution

We prove the finite inequality
~~~math
             t_{j,1}\ll\ln(2n)+\sqrt{G_j\ln(2n)}.                      \tag{8}
~~~
This part does not use the fourth-root estimate. In the following proof put $Q=Q_j$, $d=d_j\le n$, $G=G_j$ and retain the increments $r_i$ of this polynomial. Define $\delta_l=r_l-r_{l+1}\ge0$. Telescoping gives
~~~math
           G=\sum_{l=1}^{2n-1}\min(l,2n-l)\delta_l.                    \tag{9}
~~~

### The two norms of a convolution matrix

Let $F_l$ be the unique monic degree-$`l`$ minimizer of $`\|QF_l\|_2`$, so $`\|QF_l\|_2=e^{r_{l+1}}`$. Its roots have modulus at most one, since replacing an outside root by its reflection across the circle would strictly decrease the norm by Parseval. Dividing $QF_l$ by one factor $T-z$ of $F_l$ gives
~~~math
               e^{r_l}\le\|QF_l/(T-z)\|_2\le(d+l)e^{r_{l+1}}.
~~~
Indeed synthetic division from the leading coefficient is a sum of at most $d+l$ shifted truncations with weights of magnitude at most one. Thus $\delta_l\le\ln(3n)$ through $2n-1$. For $0\le h\le n$ split the first $n$ losses after $h$ and use (9) to get
~~~math
        r_1-r_{n+1}\le h\ln(3n)+G/(h+1)
             \ll \ln(3n)+\sqrt{G\ln(3n)}
~~~
with $h=\lfloor\sqrt{G/\ln(3n)}\rfloor$. This choice fits since $G\le D(n)\le na_j$. Consequently
~~~math
       \ln\|A_n(Q)\|_{\rm op}\le\ln n+2r_1
                    \ll\ln(2n)+\sqrt{G\ln(2n)},                       \tag{10}
~~~
using its trace and $r_{n+1}\le a_j$.

For the inverse bound use the inner product given by integration on the unit circle with weight $|Q|^2$ and normalized angular measure. Write $`F^*(T)=T^{\deg F}\overline{F(1/\bar T)}`$. Orthogonality gives
~~~math
        F_l=TF_{l-1}+c_l F_{l-1}^*,\qquad
        |c_l|^2=1-e^{-2\delta_l}.
~~~
Indeed $F_l-TF_{l-1}$ has degree below $l$ and is orthogonal to $T,\ldots,T^{l-1}$. This one-dimensional space is spanned by $`F_{l-1}^*`$, by reversing the orthogonalities for $F_{l-1}$. Apply Pythagoras to $`TF_{l-1}=F_l-c_lF_{l-1}^*`$ and use invariance of norm under reversal. Therefore on the circle
~~~math
 \ln\|F_l\|_\infty
       \le\sum_{i\le l}|c_i|
       \le\sqrt{2G\sum_{i=1}^{2n-1}\frac{1}{\min(i,2n-i)}}
       \ll\sqrt{G\ln(2n)}\qquad(0\le l<2n).
~~~
The coefficient vectors of $e^{-r_{l+1}}F_l$ form an orthonormal basis for the inner product with matrix $A_{2n}$. Thus $`\mathop{\mathrm{tr}}(A_{2n}^{-1})`$ equals the sum of the squared Euclidean norms of these vectors. By $r_{l+1}\ge0$ and Parseval we get
~~~math
      \ln\|A_{2n}^{-1}\|_{\rm op}\ll\ln(2n)+\sqrt{G\ln(2n)}.           \tag{11}
~~~

### Passing to the smallest angle

The least eigenvalue of the whitened matrix in (1) is $1-\sqrt{\lambda_{j,1}}$ by singular value decomposition. It is at least $`1/(\|A_n\|_{\rm op}\|A_{2n}^{-1}\|_{\rm op})`$ by the Rayleigh quotient. Since $1-\lambda_{j,1}\ge1-\sqrt{\lambda_{j,1}}$, (10) and (11) prove (8).

## Discarding the largest contributions

By (8) the first sum in (2) is at most an absolute multiple of
~~~math
   \sum_j \frac{j k_j}{n a_j}
        +\sum_j \sqrt{\eta_j}\sqrt{\frac{j k_j^2}{n a_j}} .
~~~
The first series converges by (4) and $n=2^j$. Cauchy–Schwarz bounds the square of the second by
~~~math
   \left(\sum_j\frac{\eta_j}{(\ln j)^{3/2}}\right)
   \left(\sum_j\frac{j k_j^2(\ln j)^{3/2}}{n a_j}\right).
~~~
The first factor is finite by partial summation in (6), and the second is bounded by a constant times $\sum_j1/(j(\ln j)^{3/2})$ by (4). This proves (2). Together with the summability of the normalized degree costs it gives
~~~math
                   \sum_{j\ge j_0}(\eta_j-b_j)<\infty .
~~~
All differences are nonnegative. Equation (6) and monotone convergence now prove the Abel criterion. More explicitly, with $U_J=\sum_{j_0\le j\le J} b_j$,
~~~math
         \tfrac12 U_J-O(1)\le\ln(1/a_J)\le 2 U_J+O(1).                \tag{12}
~~~
The endpoint terms are bounded since $\eta_j\le1$.

## Obtaining the matrices from one finite cyclic group

For a deterministic construction at a fixed sufficiently large $n$, let $\mathcal S$ be the nonzero signed integer polynomials of degree below $2n$. Choose a prime $p$ such that each member splits completely over $\mathbb F_p$ after ignoring an initial power of $T$. Test ordinary binary sums on the first $2n$ powers of each $x\in\mathbb F_p^\times$ of order at least $2n$. Collect the noncyclotomic unit factors over $\mathbb Q$ of the nonzero integer differences of colliding pairs. Minimize $L_Q(n)$ over this finite list, comparing the integers $4^d\det A_n(Q)$.

To ensure the order restriction, choose $p$ larger than
~~~math
                     \big(2\sqrt{2n}\big)^{2n}.
~~~
Each nontorsion unit factor of a member of $\mathcal S$ has degree below $2n$ and measure at most $\sqrt{2n}$. For any root $\alpha$ and $1\le l<2n$, the nonzero integer norm of $\alpha^l-1$ has absolute value at most $2^{\deg\alpha}M(\alpha)^l<p$. Hence every reducing root of this factor has sufficient order.

Such primes exist. In the common splitting field take an integral primitive element with monic minimal polynomial $J$. All roots of the finitely many polynomials under consideration can be expressed in this element with one common denominator. Infinitely many primes divide nonzero values of $J$ on integers. Indeed if only primes in a fixed finite set with product $B$ did, take $J(t)=c\ne0$ and use $J(t+c B u)/c$, a nonconstant integer polynomial in $u$ congruent to one modulo $B$. At sufficiently large $u$ it has a prime divisor outside the set. A prime divisor of a value of $J$ outside the finite denominator exceptions supplies a root of $J$ modulo that prime and hence all the splitting identities by substitution.

Finally every minimizing $Q_j$ divides a member of $\mathcal S$. At width $n+d_j$ its first $n$ shifts are independent relations of volume $\exp D_{Q_j}(n)$. By the [projected cube bound (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) the binary log support at one of its roots is at most $2D_{Q_j}(n)+d_j\ln2\le 2n a_j<(n+d_j)\ln2$. A nonzero signed relation therefore exists, with length at most $2n$. At any reducing root it supplies a collision passing the test. This proves that the finite list contains every minimizing polynomial. The splitting prime is used only to obtain the matrices, with no size claim on the first such prime. The uniform growth question itself still concerns words of length $\lceil\log_2p\rceil$ at all large primes.

## An Abel sum of the powers of one positive operator

There is a separate regularization in the **moment index**. In the following construction restrict $S_j=B_j^{\mathsf T}B_j$ to its range. Form the orthogonal direct sums
~~~math
           S=\bigoplus_{j\ge j_0} S_j,\qquad
           W=\bigoplus_{j\ge j_0}(2^j a_j)^{-1} I_{\mathrm{ran}(S_j)} .
~~~
Then $0\le S\le I$, $W$ is positive trace class by the summability of the normalized degree costs, and $S,W$ commute. The generating function
~~~math
        \mathcal L(r)=\sum_{l\ge1}\frac{r^l}{2l}\mathop{\mathrm{tr}}(WS^l)
          =\tfrac12\mathop{\mathrm{tr}}\left(W\ln(I-rS)^{-1}\right)
              \qquad(0\le r<1)
~~~
stays bounded at one exactly in the positive-gap case. Indeed by monotone convergence its limit is $\sum_j G_j/(2^j a_j)$, and we can use (6). Each individual $`\mathop{\mathrm{tr}}(WS^l)`$ tends to zero as $l\to\infty$ by finite total weight and the strict eigenvalue inequality on each block.

We have the unconditional bound
~~~math
         \boxed{\displaystyle
               \mathcal L(r)\ll\ln\left(2+\ln\frac1{1-r}\right).}        \tag{13}
~~~
Put $T=\tfrac12\ln(1/(1-r))$ and $u_j=\ln(1/a_j)$. A block contributes at most $\min(G_j,d_j T)/(2^j a_j)$. By (6) and (7) the total is bounded by a constant times
~~~math
       \sum_j (u_{j+1}-u_j)\min(1,T e^{-u_j/3}/u_j).
~~~
Since $u_j>1$ and $u_{j+1}-u_j\le\ln2$, each summand is at most a constant times the integral of $\min(1,T e^{-u/3}/u)$ between $u_j$ and $u_{j+1}$. Integrate up to infinity, splitting at $3\ln(2+T)$, to get (13).

Equivalently for the finite positive spectral measure
~~~math
       \mu=\sum_{j\ge j_0}\frac1{2^j a_j}
                       \sum_{\lambda_{j,i}>0}\delta_{t_{j,i}}
~~~
on the logarithmic scale we have $`\int\min(t,T)\,d\mu(t)\ll\ln(2+T)`$, by the very same proof. In particular for every $\epsilon>0$,
~~~math
       \int\frac{t}{\ln^{1+\epsilon}(2+t)}\,d\mu(t)<\infty .            \tag{14}
~~~
To check this, split $t>e$ into $e^l<t\le e^{l+1}$. The first moments over these intervals have partial sums $O(l+1)$ through index $l$. Partial summation gives (14). The outstanding estimate is the unweighted first moment $`\int t\,d\mu(t)<\infty`$. By (2) one can discard the two specified parts of the spectrum in trying to prove it.
