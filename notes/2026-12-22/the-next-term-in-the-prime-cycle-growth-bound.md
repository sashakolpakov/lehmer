# The next term in the prime cycle growth bound

The weights at the primes can follow both the local density of primes
and the moving endpoint of their support. This gives two further
terms in the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md),
where the previous error inside the cube was $o(1)$. An implicit
version computes corrections to any fixed order in inverse logarithms.
The leading coefficient remains $9/4$.

## The bound at every prime

Take an odd prime $p$, put $`n=\lceil\log_2 p\rceil`$, and let $x$ have
order at least $n$ modulo $p$. Write

~~~math
       g=\frac1n\ln\left|\left\{\sum_{i=0}^{n-1}\epsilon_i x^i
               \bmod p:\epsilon_i\in\{0,1\}\right\}\right|,
       \qquad D=\ln n,\qquad y=\ln D,\qquad v=\ln y-\ln(4/3).
~~~

There is an absolute $C>0$ such that, for all sufficiently large $n$,

~~~math
 \boxed{\displaystyle
 g\ \ge\ \frac{9}{4D^3}\left[
 y-\frac v2-\frac{25}{36}
 +\frac{v+158/81}{4y}
 +\frac{v^2/2+(77/81)v+590/2187}{8y^2}
 - C\frac{(\ln y)^3}{y^3}\right]^3 .}                               \tag{1}
~~~

Both displayed corrections following $-25/36$ are eventually positive.
The bound still tends to zero.

The same inequality holds for the log Mahler measure $H$ of every
nontorsion algebraic unit of sufficiently large degree $d$, with
$D=\ln d$ and $y,v$ defined from this $D$. When no quotient of two
distinct conjugates is a root of unity, we can take

~~~math
             D=\ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|                \tag{2}
~~~

as $H\to0$, where $P$ is the monic minimal polynomial. The proof
below also shows $D\to\infty$ in this case.

## A lower bound given by four scalar equations

For $H>0$ sufficiently small let $R$ be the larger positive solution
of $e^R=\kappa H^{-2/3}R$, and set

~~~math
 \kappa=(3/2)^{1/3},\qquad a=\sqrt{3/2},\qquad
 X=e^R,\qquad Z=\sqrt{X/R},\qquad w=1/R .
~~~

In particular $a=HXZ/R$ and $`Z=\sqrt\kappa\,H^{-1/3}`$. Use the interval
$[b,2]$ where $b=e^{-1/(2w)}$, and put

~~~math
        \ell(x)=1+w\ln x,\qquad d\mu(x)=dx/\ell(x).
~~~

Define $`A,B,C_*,t`$ by the solution near $(a/2,a/6,a/2,1)$ of

~~~math
 \begin{aligned}
   f(x)&=\frac{\ell(x)-a(Ax+B)}{C_*}\quad(b\le x\le t),
           \qquad f(x)=0\quad(t\lt x\le2),
   \\ A&=\int f\,d\mu,\qquad B=\int x f\,d\mu,\qquad
   C_*=\int f\,dx,\qquad
   \ell(t)=a(At+B).
 \end{aligned}                                                       \tag{3}
~~~

For the discriminant defect (2) under its stated hypothesis, and also
for $D=\ln d$ without that hypothesis, we prove with absolute constants
$`c,C_1>0`$

~~~math
             \boxed{\displaystyle
        D\ge ZR\left(C_*(1/R)-C_1 e^{-c\sqrt R}\right).}             \tag{4}
~~~

Here $`C_*(w)`$ denotes the solution component in (3). The same
implicit inequality holds with $D=\ln n$ and $H=g$ along every
sequence of the prime cycle inputs with $g\to0$.

### Existence and the variational identity

At $w=0$ use $b=0$, $\ell=1$. The solution has $`f=a(1-x)_+`$,
where the subscript denotes positive part. To apply the implicit
function theorem, multiply each of the first three integral equations
by $`C_*`$ and move the integral to the left. Their Jacobian in
$`(A,B,C_*)`$ at zero is

~~~math
      a\begin{pmatrix}
       1 & 1 & 1/2
       \\ 1/3 & 1 & 1/6
       \\ 1/2 & 1 & 1
      \end{pmatrix}
~~~

with determinant $a^3/2$. The derivatives in $t$ of those three
equations vanish at this point and that of $\ell(t)-a(At+B)$ is
$-3/4$. The integral equations are smooth at zero. Indeed for
$w\le0$ sufficiently close to zero we extend them by $b=0$ and the
same integral formulas. The denominators $\ell(x)$ are at least
$1/2$ throughout the intervals of integration. At every fixed order,
the integrand derivatives are bounded by a constant times a polynomial
in $`|\ln x|`$, integrable down to zero. The moving lower endpoint for
$w>0$ contributes boundary terms bounded by $b$ times a polynomial
in $1/w$, tending to zero. This proves smoothness and gives a unique
local branch.

For small positive $w$, the numerator of $f$ at $b$ tends to $1/4$.
It is concave, vanishes at $t$, and has negative derivative there.
Thus $f$ is nonnegative on the whole interval. Write
$`J=\int f^2\,d\mu`$. Multiplying the first line of (3) by $f$ and
integrating gives

~~~math
            \frac{2\int f\,dx-2a A B}{1+J}=C_* .                    \tag{5}
~~~

In fact $f$ maximizes the quotient in (5) over nonnegative
square-integrable functions on $[b,2]$, with $A,B,J$ calculated from
the function in question. In $L^2(d\mu)$ put

~~~math
      T u=C_*u+a\left(x\int u\,d\mu+\int x u\,d\mu\right).
~~~

Its least eigenvalue tends to $a(1/2+2-4/\sqrt3)>0$. Indeed the two
eigenvalues of the rank-two part are
$`a(\langle1,x\rangle\pm\|1\|\|x\|)`$, by restriction to its span.
The function $Tf-\ell$ is nonnegative and vanishes wherever $f>0$.
Consequently $`C_*+\langle u,Tu\rangle-2\langle u,\ell\rangle`$
is minimized at $f$ over $u\ge0$, by expanding at $f$. Its value
there is zero by (5). This proves the assertion about the quotient.

## From prime weights to the implicit bound

First assume no quotient of distinct conjugates is torsion. For
integer multiplicities $l\ge1$ and $`b_j\ge0`$ at finitely many primes
$j$, let

~~~math
        W=l+\sum b_j,\qquad U=l+\sum j b_j,\qquad
        S=l^2+\sum b_j^2.
~~~

The [folded determinant bound (3)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution)
after dropping its nonnegative radial saving gives

~~~math
        (D+\ln W) S\ \ge\ 2l\sum b_j\ln j-2H W U .                   \tag{6}
~~~

Here $D$ is (2). In brief, give the roots of $P$ multiplicity $l$
and their $`j`$th powers multiplicity $`b_j`$. Each powered order has
the full degree and its discriminant is divisible by that of $P$.
The resultant between $P$ and the $`j`$th powered polynomial is
divisible by $j^d$ by Frobenius. All root lists are disjoint by
their distinct heights. Comparing these lower bounds for the squared
confluent Vandermonde determinant with the folded Hadamard bound
$dS\ln(dW)+2dHWU$ for its logarithm gives (6).

Choose $l=\lceil X^3\rceil$. On primes in $[\sqrt X,2X]$ take
$`b_j`$ to be the nearest integer to $l f(j/X)/Z$, zero elsewhere.
Writing $`u_j=b_j/l`$, we have for some absolute $c>0$

~~~math
 \begin{aligned}
   \frac{1+\sum u_j}{Z}&=A+O(e^{-c\sqrt R}),&
   \frac{1+\sum j u_j}{XZ}&=B+O(e^{-c\sqrt R}),
   \\ \sum u_j^2&=J+O(e^{-c\sqrt R}),&
   \frac{\sum u_j\ln j}{ZR}&=\int f\,dx+O(e^{-c\sqrt R}).
 \end{aligned}                                                       \tag{7}
~~~

For details use $`\pi(y)=\mathop{\mathrm{Li}}(y)+O(y e^{-c\sqrt{\ln y}})`$,
for example by adding the two classes of a fixed quadratic extension
in [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3).
The functions $f,xf,f^2,f\ell$ have bounded sup norm and total
variation uniformly in $R$. This follows from (3), monotonicity of
$\ell$ and the bounded parameters. Partial summation for each of
these functions $v$ gives, decreasing $c$ if needed,

~~~math
        \frac{1}{Z^2}\sum_{\sqrt X\le j\le 2X,\ j\ {\rm prime}}
                 v(j/X)=\int_b^2 v\,d\mu+O(e^{-c\sqrt R}).
~~~

Indeed $`d\mathop{\mathrm{Li}}(Xx)=Z^2 dx/\ell(x)`$. For the last
line of (7) use $\ln j=R\ell(j/X)$. Rounding $`u_j`$ changes each by
at most $1/l$ on $O(X)$ sites, and $1/Z$ is exponentially small
in $R$. These errors fit (7). Also $\ln W=O(R)$. Divide (6) by
$l^2 ZR$, use $HXZ/R=a$, and apply (7) and (5). This proves (4).

For general conjugates, partition them into classes according as
their quotient is a root of unity. By Galois transitivity the classes
all have the same size. Their products form one Galois orbit of
nontorsion units, with no torsion quotient between two different
products. Indeed each product is the corresponding power of a class
member times a root of unity. The log measure is unchanged, since
the moduli within each class agree. Applying the result to a product
and using that its degree is at most $d$ proves (4) with $D=\ln d$.

## Computing the corrections

Write $`A=(a/2)A_0`$, $`B=(a/6)B_0`$ and $`C_*=(a/2)C_0`$. These three
normalized functions and $t$ all start at one. For $j=0,1,2$ put

~~~math
             I_j=\int_b^t\frac{x^j}{1+w\ln x}\,dx .
~~~

For computing Taylor coefficients to any fixed order the equations
are

~~~math
 \begin{aligned}
   3A_0 C_0 &= 8t-6 A_0 I_1-2B_0 I_0 ,
      \\ B_0 C_0 &=4t^2-6 A_0 I_2-2B_0 I_1 ,
      \\ 3 C_0^2 &=3A_0 t^2-8wt ,
      \\ 3 A_0 t+B_0 &=4+4w\ln t .
 \end{aligned}                                                       \tag{8}
~~~

The terms omitted here vanish to every order at zero. In the first
two lines they come from integrating $1,x$ down to $b$ in place of
zero. For the third line use
$`\int_0^t \ell(x)\,dx=t(1+w\ln t-w)`$ and substitute the last line.
Omitting the lower endpoint here costs $O(b)$ as well.

For $e=j+1$ the needed rule through degree $k$ is

~~~math
 I_j=t^e\sum_{i=0}^k\frac{i!\,w^i}{e^{i+1}}
                 \sum_{l=0}^i\frac{(-e\ln t)^l}{l!}
                     +O_k(w^{k+1}).                                \tag{9}
~~~

Expand the reciprocal in the integral by the finite geometric
identity. The integrated remainder is bounded by
$`2w^{k+1}\int_0^2 x^j|\ln x|^{k+1}dx`$. The terms of the expansion
can be integrated from zero at an exponentially small cost.
Repeated integration by parts gives (9).

For clarity the coefficients of $w,w^2,w^3$ obtained from (8) are

~~~math
 \begin{array}{c|rrr}
       & w & w^2 & w^3\\ \hline
 A_0 & 1/9 & -205/324 & -16991/4374
 \\ B_0 & 0   & 5/9      & 139/36
 \\ C_0 & -25/18 & -67/81 & -4687/8748
 \\ t   & -1/9   & 101/324 & 25369/8748
 \end{array}
~~~

One way to reproduce the table is to put the polynomials found
through degree $k-1$ into the left sides minus right sides of (8),
using (9). Negate the coefficient of $w^k$ in this vector and solve
for the four new coefficients in the table order with matrix

~~~math
      \begin{pmatrix}
       6&2&3&0
       \\ 2&2&1&0
       \\ -3&0&6&-6
       \\ 3&1&0&3
      \end{pmatrix}.
~~~

In particular with $`c_0=\kappa^2/2`$, $`b_1=25/18`$, $`b_2=67/81`$
and $`b_3=4687/8748`$, equation (4) gives

~~~math
      D\ge c_0 H^{-1/3}
       \left(R-b_1-\frac{b_2}R-\frac{b_3}{R^2}
                               -O(R^{-3})\right).                    \tag{10}
~~~

## Inversion and the ordinary counts

To justify inversion, take an absolute constant $`C_2`$ large enough
and replace the error in (10) by $`-C_2/R^3`$. Call the bracket $F(R)$.
As a function of $u=H^{-1/3}$ on its large branch,
$`c_0 u F(R)`$ is strictly increasing, since $R-\ln R=\ln(\kappa u^2)$
and $F,F'$ are positive there. Consequently the upper bound on $u$
is obtained by solving $`D=c_0uF(R)`$. The same monotonicity holds
for the smooth right side of (4) at large $u$.

At equality eliminate $u$ to obtain

~~~math
       R=2y+\ln(8/3)-\ln R-2\ln(F(R)/R),
                   \qquad y=\ln D .
~~~

Here $`\kappa/c_0^2=8/3`$. With $Y=2y$ and
$v=\ln Y-\ln(8/3)$, substitution gives

~~~math
 R=Y-v+\frac{v+2b_1}{Y}
    +\frac{v^2/2+(2b_1-1)v+b_1^2+2b_2-2b_1}{Y^2}
    +O((\ln Y)^3/Y^3).
~~~

Indeed $`-2\ln(F(R)/R)=2b_1/R+(b_1^2+2b_2)/R^2+O(R^{-3})`$.
The displayed approximation satisfies the equation to the indicated
error and the derivative of the left side minus the right side
tends to one. Thus

~~~math
 \frac{F(R)}{2}
   =y-\frac v2-\frac{b_1}{2}
      +\frac{v+2b_1-b_2}{4y}
      +\frac{v^2/2+(2b_1-1-b_2)v+b_1^2+2b_2-2b_1-b_3}{8y^2}
      +O\left(\frac{(\ln y)^3}{y^3}\right).
~~~

Now $`(2c_0)^3=9/4`$, $`2b_1-b_2=158/81`$ and
$`b_1^2+2b_2-2b_1-b_3=590/2187`$. Cubing $`c_0F(R)/D`$
proves (1) for $H$. This suffices uniformly in large degree since the
right side tends to zero and (10) applies whenever $H$ is small.

Finally let $`H_j`$ be the smallest positive log measure of an
algebraic unit of degree at most $j$. The
[binary transfer theorem (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md)
gives $`g\ge\min(H_{n-1},10^{-14}/144)`$ at every eligible input.
For $g\to0$ the minimizing unit has $`H_{n-1}\le g`$. Applying (4)
to that unit and using monotonicity yields (4) with $H=g$ and
$D=\ln n$. This proves (1) for the original prime cycle as well.
