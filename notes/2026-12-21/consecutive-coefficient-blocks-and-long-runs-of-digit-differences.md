# Consecutive coefficient blocks and long runs of digit differences

## A saving from the Fourier transforms of the blocks

Use the [proper digit box and the trajectory count](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-finite-problem-about-a-box-with-unique-readings). Thus $B=2^k$, $k\ge1$, the multiplier $x$ modulo a prime $p$ has order at least $\max(3,m^3)$, and all words of length $m$ with digits in $[0,4B^2)$ have distinct readings. Put

~~~math
 D=\left\{\sum_{i=0}^{m-1} g_i x^i:\ g_i\in\mathbb Z,\ |g_i|\lt B\right\},
 \qquad W_r=\bigcap_{j=0}^r x^{-j}D .
~~~

Suppose $r\ge m$ and $|W_r|>1$. There is one primitive transition polynomial $Q=\sum_{i=0}^m q_i X^i$ with $q_m>0$, as recalled below. Write $H_x(Q)$ for the sum of the log Mahler measures of its primitive irreducible factors vanishing at $x$, counted with multiplicity.

For each nonempty interval $I=[a,b]\subseteq[0,m]$ of at most $m$ integer positions, put

~~~math
        R_I(X)=\sum_{i=a}^b q_i X^{i-a}.
~~~

Take all probability weights $w_I$ on these intervals. Write $e(t)=\exp(2\pi i t)$, with integrals over one period of length one. Define

~~~math
 \begin{aligned}
       M_w(t)&=\sum_I w_I |R_I(e(t))|^2,
       \\ \Phi_B(Q)&=\frac12\max_w
                    \int_0^1\ln\big(1+\min(B^2,M_w(t))\big)\,dt .
 \end{aligned}
~~~

The maximum exists by compactness and continuity.

**Theorem.** With an absolute implied constant,

~~~math
 \boxed{\displaystyle
    \ln|W_r|\le O(m)+
         \left(m\ln B-m\Phi_B(Q)-(r-3m)_+ H_x(Q)\right)_+ .}          \tag{1}
~~~

Here $v_+=\max(v,0)$. Thus the block contribution adds to the height contribution. The former uses the full coefficient word of the transition, including factors discarded on passage to a field.

For example let $T_I=\sum_{i\in I}q_i^2>0$ and $`E_I=\int_0^1 |R_I(e(t))|^4\,dt`$. Then

~~~math
           \Phi_B(Q)\ge \frac{T_I^2}{8E_I}
                           \ln\big(1+\min(B^2,T_I/2)\big).           \tag{2}
~~~

Indeed the set where $|R_I|^2\ge T_I/2$ has measure at least $T_I^2/(4E_I)$ by Cauchy–Schwarz. Test the single interval there. In particular any one block with $T_I\ge B^\tau$ and $E_I\le C T_I^2$ for fixed $\tau,C>0$ gives

~~~math
                   |W_r|\le B^{(1-\epsilon)m}
~~~

for all sufficiently large $B$ and some $\epsilon=\epsilon(\tau,C)>0$. This holds already at $r=m$. For coefficients in $`\{0,1\}`$ the fourth moment counts ordered additive quadruples of the support inside the block. For signed coefficients it counts them with their coefficient products.

Two further consequences below apply to the same near-maximality hypothesis

~~~math
            B\longrightarrow\infty,\qquad
                    \ln|W_r|\ge (1-o(1))m\ln B .                    \tag{3}
~~~

All blocks must then concentrate on one common set of frequencies of measure tending to zero, in the precise sense of (10). Also every thresholded list of blocks of length $h\ge B^\tau$ has only $\exp(o(h))$ distinct patterns. We give a separate estimate allowing sparse sets of prescribed positions.

## All contiguous tests on a single integer sequence

The words $g_j$ of length $m$ reading $x^j y$ for $y\in W_r$ are unique. Regard them as polynomials. By the [transition argument](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-unique-rational-transition) there are integers $b_j$ for $0\le j<r$ with

~~~math
                 Xg_j-g_{j+1}=b_j Q,\qquad
                 b_j=(g_j)_{m-1}/q_m,\qquad |b_j|< B .
~~~

Indeed a nonzero initial word cannot shift literally for $m$ steps. A move of degree below $m$ vanishes identically, and cross multiplying any two moves to eliminate the degree $m$ coefficient gives a relation of height below $4B^2$ in the first $m$ positions. This gives proportionality. Taking the primitive part gives integral multipliers, and $Q(x)=0$ since the nonzero multiplier has magnitude below $p$. Division by $X$ would give a forbidden short relation if $q_0=0$.

Use the convention $(g_j)_{-1}=(g_j)_m=0$. Telescoping the coefficient equations gives

~~~math
       \sum_{i=a}^b q_i b_{j+i-a}
                   =(g_j)_{a-1}-(g_{j+b-a+1})_b                     \tag{4}
~~~

whenever $j\ge0$ and $j+b-a<r$. Thus *every* test in (4) has absolute value at most $2B$. This includes all subintervals of a given test. For $0\le i<m$ we have in particular

~~~math
             (g_j)_i=\sum_{l=i+1}^m q_l b_{j+l-i-1}.
~~~

Consequently any $m$ consecutive $b$'s determine $g_j$ at their starting time, and hence $y$. More precisely there is an invertible integer matrix $C$ mapping the column of these $m$ entries to $g_j$, triangular after reversing the output order, with diagonal $q_m$. Its inverse need only be rational.

## A quadratic form testing all the blocks

Let $v$ be any $m$ consecutive entries of the sequence $b$. For $\theta\in[0,1]$ use the unitary shift

~~~math
        S_\theta(v_0,\ldots,v_{m-1})
             =(v_1,\ldots,v_{m-1},e(\theta)v_0).
~~~

A coordinate of $R_I(S_\theta)v$ splits at the wrap into at most two consecutive tests in (4), with a factor $e(\theta)$ on the second. Thus each coordinate is at most $4B$ in magnitude. The positive Hermitian form

~~~math
             I_m+\sum_I w_I R_I(S_\theta)^*R_I(S_\theta)
~~~

has value at most $17m B^2$ on $v$. Its eigenvalues are $1+M_w((l+\theta)/m)$ for $0\le l<m$, by the common orthonormal eigenbasis of the shift.

Replace each eigenvalue above $1+B^2$ by $1+B^2$ and take the real part of the resulting matrix. This gives a real symmetric matrix $G$ satisfying

~~~math
            I_m\preceq G\preceq (1+B^2)I_m,\qquad
                           v^{\mathsf T}Gv\le17mB^2 .               \tag{5}
~~~

The real part has log determinant at least that of the clipped matrix, by concavity applied to that matrix and its conjugate. Use maximizing weights and average the sum of the clipped log eigenvalues over $\theta$. We can therefore fix one $G$ with

~~~math
                      \tfrac12\ln\det G\ge m\Phi_B(Q).               \tag{6}
~~~

The same $G$ works at every position and for every trajectory.

For $m\le r<3m$ this already proves (1). Center a unit cube at each distinct initial integer vector $v$. By (5) their union fits in the ellipsoid $z^{\mathsf T}Gz\le 36m B^2$. The volume of the Euclidean ball of radius $\sqrt m$ is at most $\exp(O(m))$, as follows by integrating a Gaussian. Thus the number of points is at most $\exp(O(m)) B^m/\sqrt{\det G}$.

## Keeping the gain on an invariant subspace

Suppose now $r\ge3m$. Let $T$ be multiplication by $X$ on the rational space $\mathbb Q[X]/(Q)$ in the word basis and put $U=C^{-1}TC$. The consecutive columns of $m$ values of $b$ have the form $U^jv$ for the initial column $v$ and $0\le j\le r-m$. They are integral and obey (5).

Use the [shortening of two time intervals](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#counting-by-shortening-two-time-intervals) with $N=2m+1$, $\ell=r-3m$, and the same matrix $G$ throughout. For $h=N,N-1,\ldots,m$ use the lattice and norm

~~~math
 \begin{aligned}
   L_h&=\{z\in\mathbb Z^m:U^jz,U^{\ell+j}z\in\mathbb Z^m
                                      \quad (0\le j\lt h)\},
   \\ |z|_h^2&=\frac1{512NB^2}\sum_{j\lt h}
                    \big(\|U^jz\|_G^2+\|U^{\ell+j}z\|_G^2\big),
                      \qquad \|u\|_G^2=u^{\mathsf T}Gu .
 \end{aligned}
~~~

Let $J_h$ be the greatest-rank minimum determinant sublattice and $\delta_h$ its determinant in this metric, allowing the zero sublattice of determinant one. The starting vectors have $`|v|_N^2\le m/8`$. The maps $1,U$ still contract into the next shorter metric by dropping terms. Thus $J_h+UJ_h\subseteq J_{h-1}$ and $\delta_h\ge\delta_{h-1}$. Indeed the orthogonal quotients of $J_h$ by primitive sublattices have determinant at most one, and every positive rank sublattice of the projection off $J_{h-1}$ has determinant greater than one. Project the images into this quotient and use saturation. Some $m+1\le h\le N$ has equality of consecutive ranks, so the rational span $V$ of $J_h$ is $U$-invariant and contains $J_N$.

The [Gaussian counting bound (7)](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#counting-by-shortening-two-time-intervals) applies to $L_N$ in this Euclidean metric. It gives

~~~math
                      |W_r|\le \exp(O(m))/\delta_N.                  \tag{7}
~~~

Indeed the projection off $J_N$ and the dual of $J_N$ in its span are weakly stable, exactly the hypotheses used there. If distinct readings have distinct projections, the same bound holds without the denominator.

The space $CV$ is the ideal of multiples of a primitive divisor $F$ of $Q$. If $F(x)=0$ then integral vectors in $V$ give words reading zero after applying $C$, by integrality of $C$ and Gauss's lemma. The projection alone distinguishes readings and proves (1) in this case. Otherwise write $R=Q/F$ with leading coefficient $a>0$ and degree $s=\dim V$. All irreducible factors of $Q$ vanishing at $x$ occur with full multiplicity in $R$. Thus $H_R=\ln M(R)\ge H_x(Q)$.

On $V$ the characteristic polynomial of $U$ is $R/a$. Put $V_{\mathbb Z}=V\cap\mathbb Z^m$. The [denominator estimate (8)](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#paying-for-every-expanding-root-and-for-denominators) gives

~~~math
                  [V_{\mathbb Z}:J_h]\ge a^{\ell+h-1}.
~~~

Indeed $U^{\ell+h-1}$ takes $J_h$ into $V_{\mathbb Z}$, and the coefficients of its characteristic polynomial on $V$ have common least denominator $a^{\ell+h-1}$ by the primitive product over roots of unity.

The original Euclidean covolume of $V_{\mathbb Z}$ is at least one. The change of volume on $V$ from that metric to $G$ is at least

~~~math
                 \frac{\exp(m\Phi_B(Q))}{(1+B^2)^{(m-s)/2}} .        \tag{8}
~~~

This follows from (5)–(6) by eigenvalue interlacing for the restriction to $V$. In the $G$ metric on $V$, triangularize $U$ in a complex orthonormal basis. For each diagonal entry $\lambda$, the corresponding column in the stacked norm retains all its diagonal entries after projection off earlier columns. Therefore the next volume change, from $G$ to $|\cdot|_h$, is at least

~~~math
 \begin{aligned}
 \prod_{\lambda}
 \left(\frac{\sum_{j\lt h}|\lambda|^{2j}(1+|\lambda|^{2\ell})}
                  {512NB^2}\right)^{1/2}
 &\ge (32B)^{-s}e^{\ell(H_R-\ln a)} a^{-(h-1)/2}.
 \end{aligned}
~~~

Here $h>N/2$, the geometric mean of the $h$ early squared powers is $|\lambda|^{h-1}$, and $\prod|\lambda|=|R(0)|/a\ge1/a$.

The denominator index pays for both negative powers of $a$. Combining the bounds gives

~~~math
          \ln\delta_N\ge \ln\delta_h\ge
                m\Phi_B(Q)-m\ln B+\ell H_R-O(m).
~~~

Indeed the cost $(m-s)\ln B$ in (8) is precisely allowed by the reduction from $m$ to $s$ powers of $B$ in the stacked norm. Together with (7) and the projection case this proves (1).

## A common exceptional set of frequencies

Take maximizing weights $w$ and abbreviate $M=M_w$. For every coefficient block $I$,

~~~math
           \int_{\{M\lt B^2\}}\frac{|R_I(e(t))|^2}{1+M(t)}\,dt\le1 .    \tag{9}
~~~

In fact move the weights a small distance toward the point mass at $I$. The right derivative of the objective is nonpositive. After removing the factor $1/2$, the integrand of this derivative is $(|R_I|^2-M)/(1+M)$ on $M<B^2$, its negative part with sign retained on $M=B^2$, and zero elsewhere. These bounded functions allow differentiation by dominated convergence. Moving all negative contributions to the other side gives (9) since $`\int_{\{M\le B^2\}} M/(1+M)\le1`$.

Under (3), equation (1) gives $\Phi_B(Q)=o(\ln B)$. Fix $0<\eta<2$ and take $`E=\{t:1+M(t)\ge B^\eta\}`$. Then

~~~math
              |E|\le\frac{2\Phi_B(Q)}{\eta\ln B}=o(1),
       \qquad \int_{E^c}|R_I(e(t))|^2\,dt\le B^\eta
                           \quad\text{for every }I .                  \tag{10}
~~~

The same set works for all lengths. In particular $|q_i|\le B^{o(1)}$ uniformly, by testing single sites.

There is a simultaneous statement in coefficient space. For every $h\le m$ pad each block of length at most $h$ with zeros on either side to give length $h$, allowing every placement. All these vectors have squared distance at most $2B^\eta$ from a common real subspace of dimension at most $2h|E|$. Indeed compress multiplication by the indicator of $E$ to the first $h$ Fourier modes. The matrix is real symmetric by the symmetry of $E$, with spectrum in $[0,1]$ and trace $h|E|$. Take the span of its eigenvectors with eigenvalues at least $1/2$. The squared norm off this span is at most twice the energy outside $E$ by Parseval. In particular for $h\ge B^\tau$ and $0<\eta<\min(\tau,2)$ we get a subspace of dimension $o(h)$ and squared distance $o(h)$ for **every** such placement.

## Counting threshold patterns on blocks

Here is a direct block bound which does not need the spectral estimate. For $1\le h\le m$ let $\mathcal R_h$ be the same family of zero-padded coefficient blocks of length $h$. For any $h$ consecutive entries $v$ of the sequence $b$, equation (4) gives

~~~math
                   |\langle w,v\rangle|\le 2B
                                 \quad (w\in\mathcal R_h).             \tag{11}
~~~

Choose integer thresholds $t_i$ on the $h$ sites. Take the binary patterns $`(1_{\{w_i\ge t_i\}})_i`$ as $w$ ranges over $\mathcal R_h$. Suppose a set $J$ of $s\ge1$ sites is shattered, meaning all $2^s$ patterns occur on $J$. Then

~~~math
     \boxed{\displaystyle
        \ln|W_r|\le m\ln B-
                  \lfloor m/h\rfloor s\ln\min(s,B)+O(m).}            \tag{12}
~~~

Indeed fix the entries of $v$ outside $J$ and subtract one admissible vector from the others. For each difference choose two rows realizing opposite patterns on $J$, the first matching the signs of the difference, with either choice at zeros. Their difference has the prescribed signs and magnitude at least one there. By (11) the integer vector of differences on $J$ has sum of absolute values at most $8B$. There are at most $2^s\binom{8B+s}{s}$ such vectors. Apply this to $\lfloor m/h\rfloor$ disjoint windows among the initial $m$ entries of $b$, giving the other entries fewer than $2B$ choices each. The bound $\binom{8B+s}{s}\le (e(1+8B/s))^s$ proves (12).

For any fixed $\tau>0$, (3) therefore forces the largest shattered size to be $o(h)$ uniformly for $B^\tau\le h\le m$, for all thresholds. The number of distinct patterns is then $\exp(o(h))$. Indeed for largest shattered size $s$ it is at most $\sum_{i=0}^s\binom hi$ by the Sauer–Shelah lemma. The latter bound follows by induction, as deleting one site leaves a family of largest shattered size at most $s$, while the patterns admitting both extensions have largest shattered size at most $s-1$.

## Sparse prescribed positions with errors outside them

The cost in (12) depends on the density of $J$. A stronger version applies if the two chosen rows can be made nearly equal off $J$. Suppose that for each sign pattern $\epsilon$ on $J$ there is a difference $a$ of two rows of $\mathcal R_h$ with

~~~math
      \epsilon_j a_j\ge1\quad(j\in J),\qquad
      |a_j|\le u_j\quad(j\notin J),\qquad
      \sum_{j\notin J}u_j\le\delta s,\qquad 0\le\delta<1 .
~~~

The nonnegative envelope $u_j$ must be the same for all patterns. If $L\ge1$ is an integer with $m+L(h-1)\le r$, then

~~~math
       \boxed{\displaystyle
          |W_r|^{1/m}\ll 1+\frac{B}{s(1-\delta)}+\delta^L B .}        \tag{13}
~~~

Thus $s\ge B^\tau$ suffices for a fixed proportional saving in the exponent for any fixed $\tau>0$ and $\delta<1$, at times $r\ge c m\ln B$ for any fixed $c>0$ as $B\to\infty$. Indeed one may take $L=\lfloor(c/2)\ln B\rfloor$ eventually, independently of the gaps between the prescribed sites.

For the proof let $M$ average over the forward shifts by the positions of $J$ and $N$ over the shifts off $J$ with weights $u_j/(\delta s)$, adding unused mass at zero. For $\delta=0$ simply take $N$ to be the identity. Testing the signs of a window by its chosen difference of rows gives

~~~math
                     M|b|\le 4B/s+\delta N|b| .
~~~

These two averages commute since they are polynomials in the shift. Induction gives

~~~math
                     M^L |b|\le \frac{4B}{s(1-\delta)}+\delta^L B=:C
~~~

wherever the next $L(h-1)$ positions exist, using $|b_i|\le B$.

Sum over the first $m$ sites and average over a uniform trajectory. Some fixed shift in the support of $M^L$ therefore gives an $m$-tuple with expected sum of absolute values at most $mC$. These tuples are distinct for distinct trajectories. For $v$ uniform on them and $t=1/(1+C)$, Jensen's inequality gives

~~~math
           |W_r|e^{-tmC}\le |W_r|\mathbb E e^{-t\|v\|_1}
                    \le (1+2/(e^t-1))^m .
~~~

This proves (13).

The estimates give structural restrictions on the transition polynomial at any near-maximal input. They do not exclude all polynomials with the common frequency concentration in (10), so the uniform positive gap remains open.
