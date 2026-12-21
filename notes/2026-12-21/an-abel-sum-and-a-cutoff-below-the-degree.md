# An Abel sum and a cutoff below the degree

## Two limits with the same leading term

Let $P$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$, with no root of unity as quotient of distinct roots. Suppose along a sequence with $d\to\infty$ that

~~~math
      H=\ln M(P),\qquad
      H\left(\frac{\ln d}{\ln\ln d}\right)^3\longrightarrow 9/4 .
~~~

This is the limiting case of the [lower degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). Whether it can occur is open. We do not require strict degree records. Fold each root $\alpha_i$ into the unit disk by $z_i=\alpha_i/\max(1,|\alpha_i|)^2$ and put

~~~math
       s_j=\sum_{i=1}^d z_i^j,\qquad
       F(u)=\sum_{j\ge1}\frac{|s_j|^2}{j}u^j,\qquad X=d\ln d.
~~~

Then for **any** choice of integers $K$ with $d/\ln\ln d=o(K)$ and $K=o(d)$,

~~~math
 \boxed{\displaystyle
        F(e^{-1/K})\sim\sum_{j=1}^K\frac{|s_j|^2}{j}\sim X.}           \tag{1}
~~~

For example one may take $K=\lfloor d/\sqrt{\ln\ln d}\rfloor$. The full leading term therefore survives a cutoff well below the degree. The proof uses positivity twice. The small energy of a sum of measures bounds the high frequencies of a **single** summand because all measures are nonnegative. The nonnegative coefficients of $F$ then transfer that estimate to sharp and Abel cutoffs. There is no assumption of regularity as the degree varies.

## An almost constant sum of positive densities

On the circle of length one use the kernel $V(y)=-\ln|1-e^{2\pi\mathrm i y}|$ and the bilinear form $`\mathcal B(f,g)=\int(V*f)g`$. For a real bounded density $f$ write

~~~math
        \mathcal E(f)=\mathcal B(f,f)
                =\sum_{j\ge1}|\widehat f(j)|^2/j .
~~~

Use $\lambda=1/(d\ln^3 d)$. For $a=1$ and primes $a$ define $f_a$ by summing the $d$ Poisson densities centered at the arguments of $z_i^a$, with radii $e^{-\lambda}|z_i|^a$. Thus each $f_a$ has mass $d$. In particular $|\widehat f_1(j)|=e^{-\lambda j}|s_j|$. The pairing is

~~~math
           \mathcal B(f_a,f_b)
             =-\sum_{i,k}\ln|1-e^{-2\lambda}z_i^a\overline{z_k^b}|.
~~~

For $|w|\le1$ and $0<t<1$ we have $|1-tw|^2\ge t|1-w|^2$. Thus the contraction costs at most $\lambda$ per pair off a diagonal. Using the [folded distance bound (8)](linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess), we obtain

~~~math
 \begin{aligned}
   \mathcal B(f_a,f_b)
       &\le d(a+b)H+d^2\lambda-\ln|\mathop{\mathrm{Res}}(P_a,P_b)|
                                      &&(a\ne b),
   \\ \mathcal E(f_a)
       &\le d\ln\frac1{1-e^{-2\lambda}}+2daH+d^2\lambda
                    -\ln|\mathop{\mathrm{disc}}P_a|.
 \end{aligned}                                                       \tag{2}
~~~

Here $P_a$ is the minimal polynomial at power $a$, of degree $d$ by the quotient hypothesis. The polynomials for distinct positive exponents are coprime since their log measures differ. Every discriminant has absolute value at least one. For prime $r$, the resultant with $P$ has absolute value at least $r^d$ by Frobenius.

Use the [weights at parameter zero](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) with $L=\ln(1/H)$, $Y=H^{-2/3}L$, weight $l$ at one and weights $b_r$ at primes $r\ll Y$. The diagonal upper bounds in (2) are $X+o(X)$ uniformly, since $YH\to0$. Write

~~~math
           W=l+\sum b_r,\quad U=l+\sum r b_r,\quad S=l^2+\sum b_r^2,
           \qquad A=f_1+\sum_r (b_r/l)f_r .
~~~

As in [the equality calculation (4)](the-binary-generating-function-at-the-lower-degree-bound.md#near-equality-in-the-angular-estimate), the weights satisfy

~~~math
 \begin{aligned}
    W&\sim1,\qquad l\asymp H^{1/3},\qquad S\asymp l^2,
    \\ 2l\sum b_r\ln r-2HWU&=(1+o(1))S\ln d .
 \end{aligned}
~~~

These are asymptotics for the weights alone. Substituting (2) gives

~~~math
    0\le l^2\mathcal E(A)
      \le (X+o(X))S+2dHWU-2dl\sum b_r\ln r+d^2\lambda W^2
      =o(l^2 X),
~~~

since $d^2\lambda=o(l^2 X)$. Retaining the actual diagonal term at one also subtracts $l^2(X-\mathcal E(f_1))$ from the upper bound up to $o(l^2 X)$. It follows that

~~~math
   \mathcal E(f_1)=X+o(X),\quad
   \mathcal E(A)=o(X),\qquad
   A\ge f_1\ge0,\quad M:=\int A=d W/l\asymp X/\ln\ln d.              \tag{3}
~~~

## The high frequencies of one summand

Let $P_t$ denote convolution with the Poisson density of radius $e^{-t}$, so that

~~~math
      \int_0^\infty \|P_t g-\textstyle\int g\|_2^2\,dt=\mathcal E(g)
~~~

by Parseval. Set $u=P_t f_1$ and $v=P_t A$. Since $v-u\ge0$ has integral $M-d$, we have $\int v^2\ge\int u^2+(M-d)^2$ by expanding the square. Subtracting the squares of the means and integrating gives

~~~math
 \begin{aligned}
  \sum_{j\ge1}(1-e^{-2j/K})e^{-2\lambda j}\frac{|s_j|^2}j
     &=\int_0^{1/K}\|P_t f_1-d\|_2^2\,dt
     \\ &\le \frac{2(M-d)d}K+\mathcal E(A).
 \end{aligned}                                                       \tag{4}
~~~

For $K$ as in (1) the right hand side is $o(X)$. In particular the tail beyond $K$ of the series at $e^{-2\lambda}$ is $o(X)$ since $1-e^{-2j/K}\ge1-e^{-2}$ there. The weights $e^{-2\lambda j}$ are $1+o(1)$ uniformly up to $K$. This proves the sharp cutoff in (1). For the Abel value, by positivity

~~~math
          F(e^{-2\lambda-2/K})\le F(e^{-1/K})\le F(e^{-2\lambda}).
~~~

The outer difference is exactly the left hand side of (4). Equations (3) and (4) prove the remaining claim.

In particular a fixed relative shortfall from $d\ln d$ in either term of (1) would exclude such a sequence. A proof of that shortfall is missing. Even excluding equality in the degree bound would still allow vanishing log measures at slower rates.

## A bound away from equality

Now keep the quotient hypothesis and suppose only that $H\to0$. Write

~~~math
 D=\ln d-\frac{\ln|\mathop{\mathrm{disc}}P|}{d},\qquad
 D_*=\frac{H^{-1/3}L}{3(2/3)^{2/3}},\qquad x=D/D_* .
~~~

The [original discriminant estimate (1)](a-radial-saving-in-the-powered-discriminant-bound.md) gives $x\ge1-o(1)$. For any $K$ with $d/L=o(K)$ and $K=o(d)$ we obtain

~~~math
 \boxed{\displaystyle
 \left(\frac1d\sum_{j=1}^K\frac{|s_j|^2}j\right)^2 D
                    \ \ge\ (1-o(1))\frac{L^3}{12H}.}                \tag{5}
~~~

The same holds for $F(e^{-1/K})/d$ in place of the normalized finite sum. This needs no assumption on the size of $D$ relative to $\ln d$. We first prove (5) for bounded $x$.

To see this take $\lambda=H/d$ in (2). For each positive integer $r$ the discriminant of $P_r$ is at least that of $P$ in absolute value by the squared index formula for the inclusion of power orders of equal rank. The diagonal upper bounds at exponents $r\ll Y$ now become $`dD+o(d D_*)`$ since $`\ln(1/H)=o(D_*)`$. Keep $Y=H^{-2/3}L$ and put $R=\ln Y$. Use $f$ from the [optimization at parameter zero](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights), stretching the prime range by $\sqrt x$. More precisely, take

~~~math
           l=\sqrt x\,R/D_*,\qquad
           b_r=\frac{R}{Y\sqrt x} f\left(\frac{r}{Y\sqrt x}\right).
~~~

Use $W,U,A,M$ as above with these weights. The same prime sums, uniform for $x$ in a compact subinterval of $(0,\infty)$, give

~~~math
 \begin{aligned}
      W&=1+o(1),\qquad \sum b_r\ln r=(1+o(1))R,
      \\ D\sum b_r^2+2H WU
        &=\sqrt x\left(\frac{D_*R}Y\int f^2+
                              2HY\int_0^\infty y f(y)\,dy\right)
                                   +o(H^{1/3}L)
        \\ &=(\sqrt x+o(1))R^2/D_* .
 \end{aligned}
~~~

The last equality is the equality case of the integral estimate (4) at the link, with $`\int y f(y)\,dy`$ equal to the integral of its tail. The choice of $f$ may vary with $H$, with uniformly bounded support and Lipschitz constant. Uniformity also follows by approximating on a fixed grid.

Keep the first diagonal exact in (2). Expanding the energy gives

~~~math
 \begin{aligned}
 \frac{l^2}{d}(\mathcal E(f_1)-\mathcal E(A))
     &\ge 2l\sum b_r\ln r-D\sum b_r^2-2HWU-o(H^{1/3}L)
     \\ &=(\sqrt x+o(1)) R^2/D_* .
 \end{aligned}
~~~

In particular the contribution $d\lambda W^2$ to the error is $O(H)$. By (4) we can subtract the entire energy of $A$ to estimate the Abel sum. For every $d/L\ll K'\le K$ with $d/L=o(K')$,

~~~math
 \begin{aligned}
    F(e^{-1/K'})
       &\ge \mathcal E(f_1)-\mathcal E(A)-2(M-d)d/K'
       \\ &\ge (1-o(1))dD_*/\sqrt x ,
 \end{aligned}
~~~

since $M=O(dH^{-1/3})$. For the sharp cutoff choose $K'=o(K)$ still satisfying $d/L=o(K')$. The tail past $K$ at this Abel parameter is at most $`e^{-K/(2K')}\mathcal E(f_1)=o(dD_*)`$ since $2\lambda\le1/(2K')$ eventually. This proves (5), using $`D_*^3=L^3/(12H)`$.

## A shorter range without the discriminant hypothesis

For arbitrary nontorsion algebraic units, even with torsion ratios, fix $0<\epsilon<1/3$ and put $K=\lceil d H^{1/3-\epsilon}\rceil$. Then for all sufficiently small $H>0$,

~~~math
         F(e^{-1/K})\ \ge\ e^{-1}\sum_{j=1}^K\frac{|s_j|^2}j
                  \ \gg_\epsilon\ d H^{-1/3}\ln(1/H).               \tag{6}
~~~

This estimate loses the sharp constant but keeps the full logarithmic factor. Here is a direct deduction. Write $E_P(m)$ for the excess of the log volume of the first $m$ coefficient shifts over $mH$. Use the [fourth root determinant estimate (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) at

~~~math
      m=\lfloor c d H^{-4/3}L\rfloor,\qquad
      k=\lceil d H^{-\epsilon/2}\rceil .
~~~

For sufficiently small fixed absolute $c>0$ it gives $E_P(m)\gg d H^{-1/3}L$ because $c^{1/4}$ dominates $c$ in the subtraction. Apply the [positive Fourier cutoff (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) with these $m,k,K$. Completing squares in its finite quadratic objective bounds that objective above by half the sum in (6). Thus

~~~math
 E_P(m)\ll \frac{\ln(m/d)}{\ln(k/d)}
           \left(\tfrac12\sum_{j=1}^K |s_j|^2/j+d+kd/(K+1)\right).
~~~

The ratio is $O_\epsilon(1)$ and $kd/(K+1)\ll dH^{-1/3+\epsilon/2}$. Absorb the two errors to get (6).

Finally this proves (5) also for $x\to\infty$. Indeed $K$ in (5) is eventually larger than $\lceil d H^{1/6}\rceil$. By positivity and (6), both the normalized finite sum and the normalized Abel sum are at least a fixed positive multiple of $`D_*`$. Multiplying their squares by $`D=xD_*`$ gives a quantity growing faster than $`D_*^3`$. Every sequence has a subsequence where $x$ stays bounded or tends to infinity, so the two arguments exhaust the possibilities.

In particular the following fixed bound on a short initial sum would suffice for a positive gap. With any one fixed $0<\epsilon<1/3$, ask whether there is a constant $C$ such that

~~~math
            \sum_{j=1}^{\lceil dH^{1/3-\epsilon}\rceil}
                         \frac{|s_j|^2}j
                 \le C d H^{-1/3}
~~~

at every sufficiently small positive log measure of a nontorsion unit. By (6) this would bound $\ln(1/H)$ absolutely. No such upper bound is proved here.

## Degree drops in the equality case

The two limits (1) also hold without any restriction on quotients of distinct roots. Indeed [the bound on exceptional primes](the-binary-generating-function-at-the-lower-degree-bound.md#dropping-the-degree-record-hypothesis) permits deleting $O(\ln d)$ indices from the prime sums when $H(\ln d/\ln\ln d)^3\to9/4$. The proof there checks that the leading terms of the weight sums are preserved. All applications of (2) in proving (1) now use powers of full degree. This observation concerns (1). In (5) we keep the quotient hypothesis.
