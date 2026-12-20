# A random quadratic weight for the two-count test

## An estimate for the generating function

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, put $H=\ln M(\alpha)$ for its log Mahler measure, and integrate over Haar characters $\chi$ of the additive group $\mathbb Z[\alpha]$. Write

~~~math
  F_N(t)=\mathbb E_\chi\exp\left(t\sum_{j=0}^{N-1}\Re\chi(\alpha^j)\right).
~~~

**Theorem.** With $t=1999/1000$, uniformly in $N\ge1$ as $H\downarrow0$,

~~~math
      \boxed{\displaystyle
        \frac{\ln F_N(t)}N\le t-H+O\left(e^{-2.17/H}\right).}             \tag{1}
~~~

A single quadratic bound for the cosine gives the exponent $t$ here. We use a mixture of two quadratic bounds. The main issue is to average the error in truncating the Gaussian integrals, since each error depends on the preceding weights.

For the [ordinary return counts](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#only-two-integers-are-needed) we obtain another equivalent test. With the same $K$ computed from $A_m$, put $L=\lceil9K/8\rceil$. It suffices to prove

~~~math
               2^L A_{m+1}\le(2^L-1)m^2 A_m .                         \tag{2}
~~~

We prove (2) through $m\le2^L\exp(cK^{1/3}\ln K)$ for an absolute $c>0$. The comparison is weaker than the one with $L=K$. The larger range is useful because the weaker comparison still suffices. The unrestricted inequality remains open.

## Two quadratic weights

Let $C_0,C_1,\ldots$ be independent and uniform on $`\{c_-,c_+\}=\{66/5,32\}`$. For $|y|\le1/2$,

~~~math
          e^{-t(1-\cos(2\pi y))}\le\mathbb E e^{-C_0 y^2}.             \tag{3}
~~~

For $|y|\le1/4$ use $1-\cos(2\pi y)\ge16y^2$ and Jensen, since $16t>22.6=\mathbb E C_0$. On the remaining interval use just the first weight. The function $1-\cos(2\pi\sqrt u)$ is concave for $0\le u\le1/4$ since $\sin v/v$ decreases up to $\pi$. At $u=1/16$ and $u=1/4$ we have $t(1-\cos(2\pi\sqrt u))-c_-u\ge\ln2$, proving (3).

Write $v_j$ for the column of $\alpha^j$ in the power basis. With $`\|\cdot\|`$ denoting distance to the nearest integer on scalars, set

~~~math
  Z_N(C)=\int_{\mathbb T^d}\exp\left(-\sum_{j\lt N} C_j\|v_j^{\mathsf T}y\|^2\right)dy,
  \qquad G_i=\sum_{j\lt i} C_j v_jv_j^{\mathsf T}.
~~~

Thus $e^{-Nt}F_N(t)\le\mathbb E_C Z_N(C)$. For $i\ge d$ define

~~~math
 A_i(C)=\min_{v_i^{\mathsf T}b=1} b^{\mathsf T}G_i b
       =(v_i^{\mathsf T}G_i^{-1}v_i)^{-1},\qquad
 J(s)=\int_{-1/2}^{1/2}e^{-s y^2}\,dy .
~~~

Here $A_i(C)$ is a real minimum. We reserve $A_j$ without an argument for the integer counts in (2). The [truncated Gaussian comparison](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison) works with these unequal weights and gives, for $A_i(C)\ge1$,

~~~math
 \frac{Z_{i+1}(C)}{Z_i(C)}
 \le\frac{J(A_i(C)+C_i)}{J(A_i(C))}
 \le\left(\frac{\det G_i}{\det G_{i+1}}\right)^{1/2}
             \exp\left(C_* e^{-A_i(C)/4}\right)                       \tag{4}
~~~

for an absolute $`C_*`$. Indeed, translate the kernel of the new phase by $y b$ for a minimizing $b$. After multiplication by $\exp(A_i(C)y^2)$ each old integrand is the supremum over integer lifts of exponentials of affine functions of $y$. The integrated density times that factor is even and convex. Relative to the truncated Gaussian it increases with $|y|$, proving the first inequality by opposite monotonicities. The second follows from the determinant lemma and the Gaussian tail estimate in [equation (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs).

## Unweighted prediction from the preceding sites

Denote the minimum with all weights one by $a_i$ and the corresponding Gram matrix by $G_i^0$. We will use

~~~math
        a_i\uparrow a_\infty=\frac1{e^{2H}-1},\qquad
        p_i=\frac1{1+a_i}\longrightarrow a=1-e^{-2H}.                \tag{5}
~~~

Indeed $\tfrac12\ln\det G_i^0$ is the log volume of the first $i-d$ shifts of the minimal polynomial. Its increments $\tfrac12\ln(1+1/a_i)$ decrease and are at least $H$ by [monic orthogonalization](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#a-laplacian-in-the-directions-of-the-power-columns). The upper bound $iH+(d/2)\ln i$ for the log volume follows by mapping to the $d$ conjugates. The absolute determinant of this Vandermonde map is at least one by integrality of the discriminant, and the row at $\beta$ has norm at most $\sqrt i\max(1,|\beta|^i)$. This proves (5).

On a block of $i+1$ consecutive columns the squared norm of the projection of either endpoint coordinate vector onto the row space is $p_i$. This follows by deleting that endpoint in the determinant lemma, since multiplication by $\alpha$ is unimodular. For the row space of all $i$ old columns the largest projection diagonal is therefore at most $p_{\lfloor i/2\rfloor-1}$ for $i$ sufficiently large. Restrict to a block of length $\lfloor i/2\rfloor$ with the given site as endpoint. Restriction can only decrease the norm of a row vector.

Number the old slots backwards by $l=1,\ldots,i$. Let $u^{(i)}$ be the minimum norm vector of the form $(v_{i-l}^{\mathsf T}b)_l$ with $v_i^{\mathsf T}b=1$, padding by zeros. Its squared norm is $a_i$. These vectors converge in $\ell^2$. Indeed, after translating the columns by $\alpha^{-i}$ the constraints use the same list $1,\alpha^{-1},\ldots,\alpha^{-i}$. For $k>i$ the first $i$ entries of $u^{(k)}$ are feasible at $i$, so orthogonality gives $`\|u^{(k)}-u^{(i)}\|_2^2=a_k-a_i`$.

Let $u$ be the limit. Applying the endpoint estimate on the block of lags $l,\ldots,i$ and then taking $i\to\infty$ for each $l$ gives

~~~math
 u_l^2\le T_l,\qquad T_l=a\sum_{j\ge l}u_j^2,\qquad
 T_1=1-a,\qquad T_l-T_{l+1}=a u_l^2 .                                 \tag{6}
~~~

In particular, if $f$ is nonnegative, bounded and nondecreasing on $[0,1]$, then

~~~math
        a\sum_l u_l^2 f(u_l^2)
         \le\sum_l (T_l-T_{l+1}) f(T_l)
         \le\int_0^1 f(s)\,ds+a f(1).                                 \tag{7}
~~~

The mesh of this upper sum is at most $a$. This controls how much of the squared norm can be concentrated in large coordinates.

## Averaging one truncation error

Let $P$ project onto the row space of the old columns in lag order. Put $w=u^{(i)}$ on its first $i$ slots, and write $X_l=C_{i-l}$. Every feasible vector has the form $w+h$ with $Ph=h$ and $w\perp h$. Subtracting $16$ from each weight in the cross term and completing the square gives

~~~math
      A_i(C)\ge \sum_l X_l w_l^2
                  -c_-^{-1}\|P\mathop{\mathrm{diag}}(X_l-16)w\|_2^2 .     \tag{8}
~~~

For any probability law $Q$ on the $i$ preceding weights $X_1,\ldots,X_i$ write

~~~math
 \bar X_l=\mathbb E_Q(X_l\mid X_1,\ldots,X_{l-1})=22.6+9.4z_l,\qquad
 -1\le z_l\le1 .
~~~

The differences $X_l-\bar X_l$ are orthogonal in $L^2(Q)$. At fixed $\alpha$ take $i$ large enough that each diagonal of $P$ is at most $2a$, by (5). Thus

~~~math
   \mathbb E_Q\|P\mathop{\mathrm{diag}}(X_l-\bar X_l)w\|_2^2
        =\sum_l P_{ll} w_l^2\,\mathbb E_Q(X_l-\bar X_l)^2
        \ll a a_i\le1 .
~~~

The remaining projected vector has squared norm at most $\sum_l(\bar X_l-16)^2 w_l^2=O(a_i)$. Thus (8) and Cauchy–Schwarz imply

~~~math
       \tfrac14\mathbb E_Q A_i(C)
          \ge B a_i-D\sum_l w_l^2\mathbb E_Q z_l^2-O(1+\sqrt{a_i}),
       \qquad B=\frac{193}{40},\quad D=\frac{2209}{1320}.             \tag{9}
~~~

Here $(x-(x-16)^2/c_-)/4=B-Dz^2$ at $x=22.6+9.4z$.

The relative entropy of $Q$ with respect to the fair product law is $\sum_l\mathbb E_Q I(z_l)$ by factoring the conditional probabilities, where

~~~math
    I(z)=\frac{(1+z)\ln(1+z)+(1-z)\ln(1-z)}2 .
~~~

Use continuous endpoint values. Adding this entropy to the left side of (9) and taking the infimum over $Q$ gives exactly $-\ln\mathbb E_C e^{-A_i(C)/4}$, by taking relative entropy against the law tilted by $e^{-A_i(C)/4}$. Set

~~~math
        f(s)=\max_{0\le z\le1}\{Dz^2-I(z)/s\}\quad(s>0),\qquad f(0)=0.
~~~

This is bounded, continuous and nondecreasing, and vanishes through $s=1/(2D)$ because $I(z)\ge z^2/2$. The cost subtracted from $B a_i$ in (9) after adding entropy is at most $\sum_l w_l^2 f(w_l^2)+O(1+\sqrt{a_i})$. As $i\to\infty$ the sum tends to $\sum_l u_l^2 f(u_l^2)$ by $\ell^2$ convergence, first restricting to finitely many slots and then bounding the tails by $D$ times their squared mass. Thus (7) yields

~~~math
 \liminf_{i\to\infty} -\ln\mathbb E_C e^{-A_i(C)/4}
        \ge\frac1a\left(B-\int_0^1 f(s)\,ds\right)-O(1+a^{-1/2}).       \tag{10}
~~~

For an explicit bound write $b_j=1/(2j(2j-1))$ and $h_k=\sum_{j=1}^k j b_j$. The series for $I(z)$ has coefficients $b_j$ on $z^{2j}$. For $s\ge h_k/D$, the polynomial $Dv-s^{-1}\sum_{j=1}^k b_j v^j$ is increasing on $[0,1]$. Evaluating it at $1$ therefore bounds $f(s)$ from above. Use the largest available $k\le3$, and the zero bound when $s<h_1/D$. Integrating the resulting three bounds gives

~~~math
  \frac12\left(B-\int_0^1 f(s)\,ds\right)
   \ge \frac12\left(B-D+\frac12+\sum_{j=1}^3 b_j\ln(D/h_j)\right)
      >2.178 .                                                         \tag{11}
~~~

Here $h_j$ are $1/2,2/3,23/30$. The strict inequality follows already by using the first five terms of $\ln x=2\sum_{k\ge0}((x-1)/(x+1))^{2k+1}/(2k+1)$ for each ratio. As $a\sim2H$, (10) gives $\mathbb E_C e^{-A_i(C)/4}\le e^{-2.17/H}$ for all sufficiently small $H$ and all $i$ beyond an index depending on $\alpha$.

## Dependence between successive errors

Choose $i_0$ beyond that index and so large that $a_\infty-1\le a_i\le a_\infty$ thereafter. Then $c_-(a_\infty-1)\le A_i(C)\le c_+a_\infty$ uniformly, also for weights varying continuously between their two values. Put

~~~math
              U_N=\sum_{i=i_0}^{N-1}e^{-A_i(C)/4}.
~~~

For $j<i$ differentiation and a rank-one inverse update give

~~~math
 \begin{aligned}
   \partial_{C_j} A_i(C)
      &= A_i(C)^2(v_j^{\mathsf T}G_i^{-1}v_i)^2 ,

  \\ v_j^{\mathsf T}(G_i^{-1}-G_{i+1}^{-1})v_j
      &=\frac{C_i}{1+C_i/A_i(C)}(v_j^{\mathsf T}G_i^{-1}v_i)^2 .
 \end{aligned}
~~~

Sum the second identity from $i=\max(i_0,j+1)$. The initial quadratic form is at most $1/c_-$ since the matrix already includes $C_j v_jv_j^{\mathsf T}$. Consequently changing any one weight changes $U_N$ by at most $O(a_\infty^2 e^{-c_-a_\infty/4})$. Exposing the independent weights successively gives

~~~math
  \ln\mathbb E_C e^{C_* U_N}
     \le C_*\mathbb E_C U_N+O(N a_\infty^4 e^{-c_-a_\infty/2})
     \ll N e^{-2.17/H}.                                                \tag{12}
~~~

Indeed each difference of conditional expectations has two opposite equally probable values bounded by the single-weight change. Apply $\cosh v\le e^{v^2/2}$ conditionally. The last error has exponential constant $c_-/4=3.3$ since $a_\infty\sim1/(2H)$.

By (5), $\det G_N\ge c_-^d\det G_N^0\ge c_-^d e^{2(N-d)H}$. Multiplying (4) from $i_0$ onward and using (12) proves

~~~math
     \ln F_N(t)\le N(t-H)+O(N e^{-2.17/H})+O_\alpha(1).
~~~

Finally $F_{N+M}(t)\ge F_N(t)F_M(t)$ by expanding in characters. All Fourier coefficients are nonnegative, and terms with each block separately constant already give the right side by translation of powers. Apply the last estimate at arbitrarily large multiples of each fixed width to remove $O_\alpha(1)$. This proves (1), including uniformity in the width.

## From the exponential average to adjacent coefficients

Take an $n$-bit prime $p$, $x$ of order at least $n$ modulo $p$, and $m=\lfloor n/2\rfloor\ge2$. Let $A_j$ count pairs of ordered lists of length $j$ in $[0,m)$ whose sums of powers of $x$ agree modulo $p$, with repetitions allowed. Put

~~~math
 M_j=A_j/m^{2j},\qquad
 K=\left\lceil\frac{4m\ln2}{-\ln M_m}\right\rceil,\qquad
 \Delta_m=1-M_{m+1}/M_m,\qquad L=\lceil9K/8\rceil.
~~~

Uniform exponential growth means there is an absolute $\gamma>0$ such that the first $n$ powers have at least $e^{\gamma n}$ distinct binary subset sums at every sufficiently large eligible input. It is equivalent to (2), or $\Delta_m\ge2^{-L}$, for all sufficiently large inputs with $K$ above some absolute threshold.

Indeed [the dimension bound and its two-count consequence](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#only-two-integers-are-needed) show that uniform growth bounds $K$. Along $K\to\infty$ they give

~~~math
             \Delta_m\ge (1-o(1))\frac r{2m},\qquad
                       r\ge \exp(c_0 K^{1/3}\ln K)
~~~

for an absolute $c_0>0$. This proves the stated width range after decreasing the constant.

Suppose now that uniform growth fails. Use [the same sequence of lifts](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#the-single-comparison-at-time-equal-to-the-width) as in the earlier comparison. The counts through $m+1$ agree with the counts at an algebraic unit $\alpha$ of degree $d\le\ln n$, $H\to0$, $1/H=o(\ln m)$, and norm packing gives

~~~math
                      \ln M_{m+1}\ge -mH-O(d\ln(4m)).
~~~

For $l=\lceil tm/2\rceil$ and $V=m^{-1}\sum_{i<m}\chi(\alpha^i)$ one has

~~~math
 M_l=\mathbb E_\chi |V|^{2l}
          \ll\sqrt m\,e^{-tm} F_m(t).
~~~

Indeed $|V|^{2l}\le e^{-tm(1-|V|)}$. Averaging $\exp(tm\Re(e^{\mathrm i\theta}V))$ over an arc of radius $m^{-1/2}$ around the aligning angle costs only an absolute factor in the exponential. Integrating over the entire circle with normalized measure thus recovers at least a constant times $e^{tm|V|}/\sqrt m$. After integration in $\chi$, the common angle average is at most $F_m(t)$ since it deletes nonnegative Fourier terms.

By (1) and the lower bound, $-\ln M_m\sim mH$ and $K\sim4(\ln2)/H$. The moments of $|V|^2$ are log convex, so their successive logarithmic drops are nonincreasing. This gives the required local estimate from a secant of length at least $m/2000$,

~~~math
      \Delta_m\le\frac{\ln M_l-\ln M_{m+1}}{m+1-l}
              \ll e^{-2.17/H}+\frac{d\ln(4m)}m=o(2^{-L}).
~~~

The last step uses $(9/2)(\ln2)^2<2.17$ and $1/H=o(\ln m)$. This contradicts (2). In this argument (1) controls the exponential average, and log convexity supplies the Tauberian step from the average and the packing bound to two consecutive counts.
