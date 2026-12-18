# The first nonsquare coefficient of the positive partition period

Let $S$ be any set of odd positive integers containing one. Define the integer counts and their generating functions by
~~~math
 P_S(t)=\prod_{m\in S}(1+t^m)^{24},\qquad Z_0(S)=1,\qquad
 Z_k(S)=[t^k]P_S(t)^k,\qquad F_S(z)=\sum_{k\ge0}Z_k(S)z^k.
~~~
Thus $Z_k$ counts selections of total size $k$ with $24k$ distinguishable copies of each permitted size. Take the fractional powers with constant term one in
~~~math
                   H_S(z)=\frac{(1-64z)^{-1/4}}{\sqrt{F_S(z)}}.
~~~
All its coefficients are integers. For the set $S_0$ of all odd sizes they are perfect squares. For every proper $S$, the first nonsquare occurs at precisely the first missing odd size $M$. There is an equivalent congruence requiring only the unmodified counts:
~~~math
             S=S_0\quad\Longleftrightarrow\quad
             32\mid Z_k(S)\quad\hbox{for every odd }k\ge3.              \tag{1}
~~~
For the score selector $`S=\{m\text{ odd}:G_m\ge e^{sm}\}`$, with $0<s\le\ln2$ fixed and $G_m$ the minimum powered coefficient score, this is equivalent to $\inf_P\ln M(P)\ge s$. Establishing the congruence at any fixed positive threshold is open. [Scores and the positive counts](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#a-positive-count-with-sharp-exponential-benchmark-64) · [Modular form of the diagonal and its branch point](the-modular-form-of-the-positive-partition-counts-and-its-first-branch-point.md)

## A hypergeometric function for the full set

Let $x=x(z)$ solve $x=zP_S(x)$ with $x(0)=0$. Lagrange inversion gives $F_S(z)=zx'(z)/x(z)$. Indeed $x/z=P_S(x)$ and
$[z^k]\ln P_S(x)=k^{-1}[t^{k-1}]P'_S(t)P_S(t)^{k-1}=Z_k(S)/k$ for $k\ge1$. Termwise logarithmic differentiation proves the identity. [Lagrange inversion](https://dlmf.nist.gov/1.10#vii)

For the full set put $q=e^{2\pi i\tau}=-x$ and write $\lambda=\lambda(\tau)$ and $\theta_3=\theta_3(0,e^{\pi i\tau})$. The level-two identity $q^{-1}\prod_{m\ {\rm odd}}(1-q^m)^{24}=256(1-\lambda)/\lambda^2$ gives
~~~math
          w=64z=\frac{\lambda^2}{4(\lambda-1)},\qquad
          F_{S_0}(z)=\frac{2}{(2-\lambda)\theta_3^4}.
~~~
The second equality follows by logarithmic differentiation of $z$ with respect to $\tau$, using $`\lambda'=\pi i\,\theta_3^4\lambda(1-\lambda)`$. This derivative also follows by differentiating $\tau=iK'/K$ in the parameter $\lambda$ using Legendre's relation and $K=\pi\theta_3^2/2$. These identities apply first near the cusp and continue as identities of germs. [Level-two product identity](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#the-square-root-for-the-full-odd-product) · [Nome and theta constants](https://dlmf.nist.gov/23.15) · [Elliptic integral derivatives](https://dlmf.nist.gov/19.4.i) · [Legendre's relation](https://dlmf.nist.gov/19.7.E1)

The quadratic transformation of Gauss's function with $a=b=1/2$ reads
~~~math
 (1-\lambda)^{1/4}\,
  {}_2F_1(1/2,1/2;1;\lambda)
     ={}_2F_1(1/4,1/4;1;w).
~~~
The hypergeometric function on the left equals $\theta_3^2$ before multiplication by the prefactor. Since $(2-\lambda)^2=4(1-\lambda)(1-w)$, choosing constant term one gives the formula for the full diagonal:
~~~math
   F_{S_0}(z)=
       \frac{1}{\sqrt{1-64z}\,{}_2F_1(1/4,1/4;1;64z)^2},
 \qquad H_{S_0}(z)={}_2F_1(1/4,1/4;1;64z).
                                                                      \tag{2}
~~~
[Quadratic transformation, DLMF 15.8.14](https://dlmf.nist.gov/15.8.E14) · [Hypergeometric evaluation of the complete elliptic integral](https://dlmf.nist.gov/19.5.E1)

## Integrality and the first omitted size

Write $(a)_k=a(a+1)\cdots(a+k-1)$, and set $b_k=8^k(1/4)_k/k!$, with $b_0=1$. Equation (2) gives $[z^k]H_{S_0}=b_k^2$. In fact $b_k$ are the coefficients of $(1-8z)^{-1/4}$. Its fourth power has integer coefficients, and successive coefficient comparison for the fourth root places them in $\mathbb Z[1/2]$. From the product formula their two-adic valuations are $k-v_2(k!)$, equal to the number of ones in the binary expansion of $k$. Thus all $b_k$ are integers.

For every $S$ and $k\ge1$, differentiation in $t$ gives
~~~math
       Z_k(S)=24[t^{k-1}]P_S(t)^k
                   \sum_{m\in S}\frac{m t^{m-1}}{1+t^m}.
~~~
It follows that $F_S=1+8V$ for an integral series $V$ with zero constant term. The expansion of $(1+8V)^{-1/2}$ has coefficient $(-2)^j\binom{2j}{j}$ at $V^j$, hence is integral. The other factor in $H_S$ has coefficient $8^k b_k$ at $z^k$ and is integral as well.

If $M$ is the first missing size, then $M\ge3$ is odd. All $Z_k$ below $M$ agree with the full counts. At $k=M$ exactly $24M$ selections disappear, each consisting of a single part of size $M$. The first differing coefficient in $H_S$ is therefore $b_M^2+12M$. This lies strictly between $b_M^2$ and $(b_M+1)^2$, because $b_3=60$ and $b_{k+1}/b_k=2(4k+1)/(k+1)\ge5$ for $k\ge1$. It proves the claim about the first nonsquare.

At every odd $k\ge3$, $b_k$ is divisible by four by its binary valuation. Hence $[z^k]H_{S_0}\equiv0\bmod16$, whereas $[z^M]H_S\equiv12M\not\equiv0\bmod16$ at a first omission. Moreover $(1-64z)^{-1/4}\equiv1\bmod16$ and $(1+8V)^{-1/2}\equiv1-4V+8V^2\bmod16$. For the latter identity, every $j\ge3$ contributes a multiple of $16$, using evenness of the central binomial coefficient. The coefficients of $V^2$ at odd indices are even by pairing unlike indices. Consequently $[z^k]H_S\equiv-Z_k(S)/2\bmod16$ at odd $k$. This proves (1), and shows that the first odd $k\ge3$ violating its divisibility is exactly $M$.

## The finite part at the modular critical point

Let $r_0=e^{-\pi}$. Use the unique $t_S\in[r_0,1/23]$ where $t_SP'_S(t_S)/P_S(t_S)=1$, and put $K_S=P_S(t_S)/t_S$. Let $\sigma_S^2$ and $\kappa_{3,S}$ be the second and third derivatives at zero of $f_S(u)=\ln(P_S(t_S e^u)/(K_S t_S e^u))$. Write $\sigma_0^2$ for the full-set value. For a first omission $M$ let
~~~math
             J_M=\sum_{m\ {\rm odd},\ m\notin S} r_0^{m-M}
                    \in [1,(1-r_0^2)^{-1}].
~~~
As $M\to\infty$, uniformly over all subsequent choices,
~~~math
 F_S(1/64)=\frac{1}{\sqrt{48\,\sigma_0^2 J_M r_0^M}}
                  +\frac{1}{\pi\sigma_0^2}+O(M^2r_0^{M/2}),
 \qquad
         \sigma_0^2=\frac{\theta_3(0,e^{-\pi})^8}{2}
                   =\frac{\Gamma(1/4)^8}{32\pi^6}.                       \tag{3}
~~~

Indeed for $z=e^{-\eta}/K_S$, $\eta\downarrow0$, the small positive inverse is $x=t_S e^u$ with $u<0$ and $f_S(u)=\eta$. Its logarithmic derivative gives $F_S=-1/f_S'(u)$. Taylor expansion on this side yields
~~~math
      F_S(z)=\frac{1}{\sqrt{2\sigma_S^2\eta}}+
                  \frac{\kappa_{3,S}}{3\sigma_S^4}+O(\sqrt\eta).
~~~
The bound is uniform since $t_S$ stays in the indicated compact interval, the fourth derivatives are uniformly bounded there and the part of size one bounds the second derivatives away from zero. The saddle estimates give $\ln(t_S/r_0)=O(Mr_0^M)$ and $\ln(64/K_S)=24J_M r_0^M+O(M^2r_0^{2M})$. Differentiating the sum of the omitted logarithms at $r_0$ to orders two and three costs $O(M^2r_0^M)$ and $O(M^3r_0^M)$ respectively. Together with the shift of the saddle, this bounds the differences of the corresponding derivatives from the full ones by the same errors. [Uniform saddle estimates](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#a-positive-count-with-sharp-exponential-benchmark-64)

For the constant term put $h(v)=\ln(P_{S_0}(e^{-v})/e^{-v})$. The level-two matrix with rows $(1,-1),(2,-1)$ sends $\tau=1/2+iv/(2\pi)$ to $1/2+i\pi/(2v)$. The modular unit above gives $h(v)=h(\pi^2/v)$ for positive $v$. Differentiating at $\pi$ gives $h'''(\pi)=-3h''(\pi)/\pi$. Since $u$ varies as $-v$ around this point, $\kappa_{3,S_0}=3\sigma_0^2/\pi$.

Finally $h(v)=\ln(256(\lambda-1)/\lambda^2)$ locally, with the real branch fixed on the vertical line. At $v=\pi$ one has $\lambda=2$, where the first derivative of the outer function is zero and the second is $-1/2$. Differentiating $\lambda(\tau/(\tau+1))=1/\lambda(\tau)$ at $\tau=i$ and using $\lambda(i)=1/2$ gives $d\lambda/dv=i\theta_3(0,e^{-\pi})^4$. This yields the variance in (3). Jacobi's identity $2\eta(i)^3=\theta_2\theta_3\theta_4$ at this point gives $`\theta_3=\sqrt2\,\eta(i)`$. Inserting the classical value of $\eta(i)$ proves the gamma expression. [Lambda transformations](https://dlmf.nist.gov/23.18.E1) · [Eta and theta constants](https://dlmf.nist.gov/23.15) · [Value of eta at the square lattice](https://dlmf.nist.gov/23.17.E3)
