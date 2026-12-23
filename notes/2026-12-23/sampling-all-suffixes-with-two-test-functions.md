# Sampling all suffixes with two test functions

For a stable recurrence, one partition of the integer positions can retain a fixed fraction of the average squared norm on **every** class, for **every** start time and initial state. Here we obtain order $1/h$ classes, where $h$ is the negative log absolute determinant. This removes a factor of $\ln^3(e/h)$ in the [earlier partition](partitioning-binary-positions-for-an-arbitrary-recurrence.md#a-partition-for-all-shifts-of-a-recurrence). In the binary counting application $1/h$ is the largest possible order.

## The uniform lower bound

Take a real invertible matrix $T$ of spectral radius less than one, and $`b=|\det T|=e^{-h}`$. There are absolute constants $c,C>0$ such that, for any power of two $a$ with $ah\le c$, we can partition $\mathbb Z$ into $a$ classes $E$ with

~~~math
 \boxed{\displaystyle
    \sum_{j\ge0,\ m+j\in E} |\langle u,T^j v\rangle|^2
    \ \ge\ \frac{1-C(ah)^{1/3}}a
               \sum_{j\ge0}|\langle u,T^j v\rangle|^2 .}             \tag{1}
~~~

This holds for all integers $m$ and all $u,v$ with the same partition. We can take $C=200$ and $c=400^{-3}$.

Use normalized circle measure. Write $\Theta$ for the finite Blaschke product with zeros at the conjugates of the eigenvalues, with algebraic multiplicity and $\Theta(0)=b$. Set

~~~math
          f(z)=\sum_{j\ge0}\langle u,T^j v\rangle z^j,\qquad
          g=z^m f/\|f\|_2
~~~

when $f$ is nonzero. As in [the two integral identities (6)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#a-partition-for-all-shifts-of-a-recurrence), $f$ is orthogonal to $\Theta H^2$, where $H^2$ consists of functions with no negative Fourier indices. In particular the functions $\Theta^j g$ for integer $j$ are orthonormal. Those with $j\ge0$ have indices at least $m$. Those with $`j<0`$ have indices strictly below $m$, by orthogonality to $z^m H^2$.

Let $`\Pi_E`$ denote projection onto the Fourier indices in $E$. We use the [weighted partition estimate (5)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#splitting-a-weighted-fourier-system), a consequence of [Marcus, Spielman and Srivastava, Theorem 1.4](https://arxiv.org/pdf/1306.3969#page=3). For $0\le w\le1$ with $\epsilon=\int w>0$ and $a\epsilon\le1/256$, one partition satisfies, on every class and for every pair of functions,

~~~math
 \left|\langle F,\Pi_E G\rangle-\frac1a\langle F,G\rangle\right|
 \le16\sqrt{\epsilon/a}\ \|F/\sqrt w\|_2\,\|G/\sqrt w\|_2              \tag{2}
~~~

whenever the quotients are defined in $L^2$. This is the operator norm estimate tested against the two quotients.

Put $\eta=(ah)^{1/3}$, $\rho=1-\eta$, and take

~~~math
 \phi(z)=\frac{1-z}{1-\rho z},
 \qquad w=\frac14|\phi(\Theta)|^2,\qquad
 F=\overline{\phi(\Theta)}g,\qquad G=\phi(\Theta)g .
~~~

Here $`|\phi|\le2`$ and both quotient norms in (2) equal two. The constant coefficient of $\phi$ is one. By the separation of Fourier indices above, $F-g$ lies strictly before $m$ and $G$ starts at $m$ or later. Hence

~~~math
    \langle F,\Pi_E G\rangle=\langle g,\Pi_E G\rangle,\qquad
    \langle F,G\rangle=1,\qquad \|G\|_2^2=\frac{2}{1+\rho}.
~~~

The last equality follows by summing the squares of the coefficients of $\phi$. The first equality is the reason for using two tests. Directly testing $g$ against itself would require dividing it by a weight vanishing at $\Theta=1$.

To compute the cost note that the integral of $\Theta^k$ is $b^k$ for $k\ge0$. Expand the Poisson kernel at $\rho$ and use
$`\rho|1-z|^2=|1-\rho z|^2-(1-\rho)^2`$ on the circle. This gives

~~~math
 \epsilon=\frac{1-b}{2(1+\rho)(1-\rho b)}
          \le\frac{h}{2\eta},\qquad a\epsilon\le\eta^2/2 .
~~~

Thus (2) applies. With $\delta=64\sqrt{a\epsilon}\le46\eta$ it gives

~~~math
 a|\langle g,\Pi_E G\rangle|\ge1-\delta,\qquad
 a\|\Pi_E G\|_2^2\le 2/(1+\rho)+\delta .
~~~

Cauchy–Schwarz on the selected indices now yields

~~~math
        a\|\Pi_E g\|_2^2
        \ge\frac{(1-\delta)^2}{2/(1+\rho)+\delta}
        \ge 1-3\delta-\eta .
~~~

This proves (1). Only $T$ and $a$ entered the choice of the weight.

## Consequence for arbitrary binary remainders

Let $F$ now denote a monic integer polynomial of degree $D>0$ with constant term $\pm1$ and $h=\ln M(F)>0$. Write $`S_F(I)`$ for the log number of binary sums of the monomials at positions in $I$ modulo $F$, and $`S_F(m)`$ for the same count on $[0,m)$. For all sufficiently small $h$ and every $m\ge D$,

~~~math
 \boxed{\displaystyle
     S_F(m)\ge mh+D\left(\ln\min\left\{\frac mD,\frac1h\right\}-O(1)\right).}       \tag{3}
~~~

Indeed use the contracting roots with multiplicities, with $v$ the image of one, as in the [passage from sampling to binary sums](partitioning-binary-positions-for-an-arbitrary-recurrence.md#from-sampling-to-binary-sums-on-each-color). For $ah\le c$ the lower sampling constant is at least $1/(2a)$. The leverage bound there is at most $2a(1-b^2)\le4ah\le1/30$. Thus triangular rounding gives at least $`\exp(Nh-O_{F,E}(1))`$ distinct prefix sums on **each** class through position $N-1$. Conversely this property requires $a\le(\ln2)/h$ by multiplying the counts and bounding their product by the number $2^N$ of words.

The [finite mask argument (9)–(10)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#keeping-the-linear-labels) therefore applies for every dyadic $a\le c/h$. For any $a-1$ disjoint independent sets of columns of the remainder map in $I$ of sizes $`b_j`$, it gives

~~~math
 S_F(I)\ge |I|h+\sum_{1\le j\lt a}
                   \left(2^{-\lfloor\log_2 j\rfloor}\ln2-h\right)b_j.              \tag{4}
~~~

Choose $a$ maximal dyadic up to $\min(m/D,c/h)$ and use $a-1$ consecutive blocks of $D$ positions. Each is independent since $X$ acts invertibly. Their contribution is $D(\ln a-(a-1)h)$, proving (3).

At a [passing input](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input), apply (3) to $`F=\prod_{i\le t}P(X^i)`$, with $P$ the lifted polynomial, $d=\deg P$, $H=\ln M(P)$, $D=dt(t+1)/2$. For $tH$ small one obtains

~~~math
   (\lambda-tH)B\ge \ln Y_t-BtH\ge
         D\left(\ln\min\left\{\frac BD,\frac1{tH}\right\}-O(1)\right),
       \qquad \lambda=(\ln2)/150 .
~~~

Even at $B/D\ge 1/(tH)$ this gain has size $D\ln(1/(tH))$ up to an additive $O(D)$. It alone cannot exclude a success at arbitrarily large $B/D$.
