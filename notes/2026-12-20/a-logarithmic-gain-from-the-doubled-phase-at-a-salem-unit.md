# A logarithmic gain from the doubled phase at a Salem unit

Consider the [coefficients of the averaged return test](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-sharp-abelian-bound-and-its-converse). We prove that along any retained sequence with a Salem lift and $r=q/m\to0$,

~~~math
 \boxed{\begin{aligned}
       1-C_0&\ge (2-o(1))r\ln(1/r),
    \\ 1-(h+1)C_h&\ge (2-o(1))a\ln(1/a),
                   \qquad a=(h+1)r\to0 .
 \end{aligned}}                                                        \tag{1}
~~~

Here $h$ may vary. The extra logarithm comes from a loss proportional to $r/u$ at the list length $j=uq$, throughout $r\ll u\ll1$ with both ratios tending to zero. In particular the difference of resolvents $D_T$ defined below satisfies

~~~math
           \boxed{\displaystyle
                  \ln 2-D_T\gg\sqrt r\,\ln(1/r)
                             \qquad(T\ge2).}                          \tag{2}
~~~

The estimates apply without selecting special powers of the Salem number. The savings still tend to zero. A uniform positive saving remains open.

## The finite counts

Take a prime $p$ of bit length $n$, an element $x$ of order at least $n$ modulo $p$ and width $m=\lfloor n/2\rfloor$. Count ordered pairs of lists of $j$ positions each in $[0,m)$ with repetitions for which the corresponding sums of powers of $x$ agree modulo $p$. Let $A_j$ count all such pairs and $B_{j,2}$ those with the first two positions on the left equal. Use

~~~math
 \begin{aligned}
     M_j&=A_j/m^{2j},\qquad q=\min\{j\ge1:(2j)^{2j}M_j\ge(2j)!\},
                         \qquad r=q/m,
  \\ b_j&=mB_{j,2}/A_j,\qquad
     w_j=\left(\frac jq\right)^2\frac{M_q}{M_{q-1}}b_j^2 ,
  \\ C_h&=\frac1q\sum_{j=2}^q(1-j/q)^h w_j,\qquad
          G(z)=\sum_{h\ge0}C_h z^h,
  \\ D_T&=G(1-1/(2T))-G(1-1/T).
 \end{aligned}
~~~

Take $h\ge0$ integral and $0^0=1$. Retain $M_{m4^{\lfloor\sqrt m\rfloor}}\ge2^{-m/2}$. We assume the [unit lift for these inputs](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-uniform-bound-down-to-short-lists) has a Salem number $\beta$ among its conjugates. Thus the degree $d\ll\sqrt m$, all returns through $m$ agree at the lift, and for $g=\ln\beta$ the log measure equals $g$. On these sequences $r\to0$ implies $g\to0$ by the [comparison at half width](from-additive-returns-to-few-conjugates-or-overlap.md#at-the-length-in-the-integer-test). Also $g\gg1/\ln^3(2m)$ and $q\sim mg/2$ by the [crossing bounds](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#at-the-integer-for-disjoint-lists). In particular $d\ln(4m)/m$ is smaller than every fixed positive power of $g$.

## A perturbation at the crossing

For this step $\beta=e^g$ may be **any** real algebraic unit greater than one, $g\to0$. Write $y_j=\arg\chi(\beta^j)$ for Haar characters of the additive group $\mathbb Z[\beta]$. Define

~~~math
 \begin{aligned}
    B(t,s)&=\frac1{2\pi}\int_0^{2\pi}
                   \exp(t\cos u+s\cos(2u))\,du,\qquad I_0(t)=B(t,0),
  \\ \tau-\ln I_0(\tau)&=g,\qquad s=g^{6/5},\qquad t+s-\ln B(t,s)=g .
 \end{aligned}
~~~

The small positive solutions $\tau,t$ exist uniquely for small $g$ since each left side increases strictly with the first argument, with derivative near one at zero. Taylor expansion gives

~~~math
  \tau=g+g^2/4+O(g^3),\quad
  \ln B(t,s)=t^2/4+O(g^{12/5}),\quad
           \frac{\tau-t}{s}=1+g/2+O(g^{6/5}).                        \tag{3}
~~~

Indeed $t=g-s+O(g^2)$ and $\tau-t=s+(\tau^2-t^2)/4+O(g^{12/5})$.

We will prove uniformly for every integer $N\ge1$ that

~~~math
  \boxed{\displaystyle
     \frac1N\ln\mathbb E\exp\left(\sum_{i\lt N}
                        (t\cos y_i+s\cos(2y_i))\right)
                           \le\ln B(t,s)+O(g^{7/3}).}               \tag{4}
~~~

The error here is $o(gs)$. The possible near equality $\beta^\ell\simeq 2$ allows a pair of opposite digits of magnitudes one and two to cost order $gs$. We first exclude this pair from a Fourier expansion, then restore its contribution by averaging a pure cosine tilt at the frequency $2-\beta^\ell$.

## Removing and restoring one pair

Take $\ell$ a nearest integer to $(\ln 2)/g$, so $0<|2-\beta^\ell|\ll g$ since $\beta$ is a unit. Put

~~~math
      \delta=\frac{ts}{2g},\qquad
      t'=\frac{t}{1-\delta},\qquad s'=\frac{s}{1-\delta},
                 \qquad B'=B(t',s').
~~~

Truncate the Fourier expansion of $\exp(t'\cos y+s'\cos(2y))/B'$ at modulus three, writing $W(y)=\sum_{|c|\le3}p_c e^{\mathrm i cy}$. The coefficients are nonnegative and symmetric, with

~~~math
 \begin{aligned}
     p_0&=1,\qquad p_1=t'/2+O(g^2),\qquad
     p_2=s'/2+O(g^2),\qquad p_3=O(g^{11/5}),
  \\ \rho&=2p_1p_2=ts/2+O(g^3),\qquad
     W(0)\le\exp(g+\rho+O(g^3)).
 \end{aligned}                                                        \tag{5}
~~~

The absolute Fourier tail is $O(s^2+g^3)=O(g^{12/5})$ by expanding the exponential to second order. For the last bound use $\ln B'-\ln B(t,s)=O(\delta g^2)$ by the gradient bound near zero, and $t'+s'-(t+s)=\delta g+O(g^3)$.

Let $\mathcal W_N(y)$ denote the sum of $\prod_{i<N}p_{c_i}e^{\mathrm i c_i y_i}$ over all such digits with the pairs

~~~math
              (c_i,c_{i+\ell})=(2,-1),\ (-2,1)
~~~

forbidden whenever both sites are present. To evaluate it, split the sites into chains modulo $\ell$. Write $J_i$ for the sum along the chain starting at $i$ and continuing by steps of $\ell$ to the right, with empty sum of words assigned weight one. For $i+\ell<N$,

~~~math
       J_i=W(y_i)J_{i+\ell}-
                  \rho\cos(2y_i-y_{i+\ell})J_{i+2\ell}.              \tag{6}
~~~

Indeed a forbidden pair cannot overlap another one on the same chain. The last singleton has sum $W(y_i)=1+O(g)$. Induction gives $J_i/J_{i+\ell}=1+O(g)>0$ uniformly since each correction to $W$ is bounded by $2\rho$ when the preceding ratio in the induction is at least $1/2$. Thus $\mathcal W_N>0$ for every choice of angles. Taking logarithms of the ratios gives

~~~math
 \begin{aligned}
   \ln\mathcal W_N(y)
      &=\sum_{i\lt N}(t'\cos y_i+s'\cos(2y_i)-\ln B')
  \\  &\quad-\rho\sum_{i+\ell\lt N}\cos(2y_i-y_{i+\ell})
                                     +O(Ng^{12/5}) .
 \end{aligned}                                                        \tag{7}
~~~

Here the error from replacing the denominators of the corrections by one is $O(Ng\rho)$.

We prove in the next sections that for $\omega=g^{7/3}$,

~~~math
                \mathbb E\mathcal W_N(y)\ll_g e^{\omega N}.          \tag{8}
~~~

Given (8), multiply (7) by $1-\delta$. Use $(1-\delta)\rho=\delta\tau+O(g^3)$ and $(1-\delta)\ln B'=\ln B(t,s)+O(g^3)$. Extending the pair sum through all $i<N$ costs $O_g(1)$, independent of $N$. Apply Hölder with weights $1-\delta,\delta$ to $\mathcal W_N$ and

~~~math
                  \exp\left(\tau\sum_{i\lt N}\cos(2y_i-y_{i+\ell})\right).
~~~

The second expectation equals the pure tilt at $\tau$ because multiplication by $2-\beta^\ell$ is an injective integer matrix of full rank on $\mathbb Z[\beta]$, hence induces a surjective map of the character torus preserving Haar probability. Its log is $O(Ng^2)$ by the [pure pressure bound (1)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates). After multiplication by $\delta$ this costs $O(Ng^{16/5})$. We get (4) with an additional $O_g(1)/N$. The unrestricted expectation in (4) is supermultiplicative in $N$ by nonnegative Fourier coefficients, retaining all words that return separately on successive blocks. Apply the bound at multiples of $N$ and let the multiplier tend to infinity to remove this last error.

## Comparing real masses with the pair excluded

We adapt the [positive Fourier comparison](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-positive-fourier-sum-compares-the-masses-of-two-small-intervals). Starting at zero apply the map $x\mapsto\beta x+c$ with weight $p_c$, reading from high to low powers. In this order the forbidden digits are $\pm1$ followed $\ell$ steps later by $\mp2$. Let $\mu_n$ denote the measure of the final real state over allowed paths of length $n$. In particular $`\mathbb E\mathcal W_N(y)=\mu_N(\{0\})`$ by orthogonality. Put

~~~math
 \begin{aligned}
      U&=\sum_{n=0}^N e^{-\omega n}\mu_n,\qquad
      E_b=U([-g^b,g^b]),
  \\  M(R)&=\int e^{\mathrm i Rx}\,dU(x),\qquad
              I(R)=\int_0^R M(v)\,dv .
 \end{aligned}
~~~

The transform of $\mu_n$ is $\mathcal W_n(R,\beta R,\ldots,\beta^{n-1}R)>0$ by (6). In particular $M$ is even and positive. For $n\ge\ell$, the ratio of the transforms at lengths $n+1$ and $n$ with respective arguments $R$ and $\beta R$ is the first chain ratio from (6). Consequently

~~~math
 \begin{aligned}
       M(R)&\le O_g(1)+e^{-\omega} W_*(R) M(\beta R),
  \\ W_*(R)&=W(R)-\rho\cos((2-\beta^\ell)R)+C g^3>0
 \end{aligned}                                                        \tag{9}
~~~

for a sufficiently large absolute $C$. The finitely many shorter terms have a bound independent of $N$.

For $0\le R\le1$ we have $`W_*(R)\le e^g+O(g^3)`$ by (5) and $2-\beta^\ell=O(g)$. For $R\ge1$ and $\beta^k R\le g^{-A}$ with fixed $A>20$, we have

~~~math
                      \prod_{j\lt k}W_*(\beta^jR)\ll_A 1.
~~~

Indeed $`\ln W_*(R)=2p_1\cos R+O(g^{6/5})`$ with cumulative error $O_A(g^{1/5}\ln(1/g))$. The linear term has bounded sum by the [geometric sum argument (3)–(4)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-finite-geometric-sum-estimate).

These facts give

~~~math
     E_b\asymp g^b I(g^{-b}),\qquad
       I(1)\ll_A(g/\omega)E_A+O_g(1),\qquad
              E_4\ll_A E_A+O_g(1).                                  \tag{10}
~~~

For the first comparison use the triangular and squared sinc kernels as in the linked positive Fourier comparison. Integrating (9) through one gives $\int_1^\beta M\ge(\omega/2)I(1)-O_g(1)$ since $g^3=o(\omega)$. For $R\ge1$ iterate (9) to bound $M(R)\ll_A M(\beta^k R)+O_g(1)$ in the product range. Integrate over $[1,\beta]$ and average over the last $\lfloor1/g\rfloor$ integers $k$ with $\beta^{k+1}\le g^{-A}$. The images are disjoint up to endpoints and $\beta^{-k}\ll g^A$, giving $\int_1^\beta M\ll_A g^{A+1}I(g^{-A})+O_g(1)$. This proves the second bound. For the third, integrate the iteration over $[1,g^{-4}]$ with $\beta^{-1}g^{4-A}\le\beta^k\le g^{4-A}$, then use $g^4 I(1)\ll_A E_A+O_g(1)$. The same squared sinc comparison gives $U([-C_0,C_0])\ll_{C_0} I(1)$ for every fixed $C_0\ge1$.

## The final nonzero digits

Write $V_b$ for the part of $E_b$ from words ending in a nonzero digit. For $b\ge4$ and sufficiently large fixed $a$ depending on $b$ we claim

~~~math
          V_a\ll_{a,b}g^{47/20}E_b+g^{1/2}V_b+g^6 I(1).             \tag{11}
~~~

Set $L=\lceil(b+2)\ln(1/g)/g\rceil$. We first record a variant of the [two-gap bound (5)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#two-nearly-cancelling-powers). For $`\sigma,\lambda\in\{\pm1,\pm2\}`$ and arbitrary real $z$, there are $O_b(g^{-1/4})$ pairs $1\le u,v\le L$ satisfying

~~~math
             |z-\beta^{-u}(\sigma+\lambda\beta^{-v})|
                               \le g^a\beta^{-u-v}                    \tag{12}
~~~

after deleting the forbidden case $\lambda=-2\sigma,\ v=\ell$. To verify this extension, put $w=gv-\ln|\lambda/\sigma|$. Except possibly at $v=\ell$ when $|\lambda/\sigma|=2$, we have $|w|\ge g/2$. In that exceptional case only equal signs remain and at most one $u$ works. Otherwise $|\sigma+\lambda\beta^{-v}|\gg g$. Taking logs gives

~~~math
        gu+\ln|z/\sigma|=\max(0,-w)+\ln(1\pm e^{-|w|})+O(g^{a-1}).
~~~

Split according to the sign of $w$. The change from $(gv,gu)$ to $(|w|,gu+\ln|z/\sigma|-\max(0,-w))$ consists of translations, a possible reflection and a shear. It preserves the absolute determinant of the evaluations of all monomials of total degree at most $D$, by triangularity or a sign change. Thus the lower bound $g^{D(D+1)(D+2)/2}$ on a nonzero determinant in the linked proof still applies. Its upper bound and the subsequent polynomial sublevel argument use only the derivative estimates for $\ln(1\pm e^{-y})$ on the range of the first coordinate and spacing at least $g$. These estimates hold unchanged in form on $g/2\le y\le gL+\ln2$, since $1-e^{-y}\gg g$ and $e^{-y}\gg g^{b+2}$. Taking the exponent $\eta=1/4$ there proves (12).

Follow the [suffix decomposition](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#counting-the-last-nonzero-digits). Take a large fixed $R$ and look back from the final nonzero digit, stopping after $R$ nonzero digits, at a gap larger than $L$ between nonzero digits, or at the beginning. With $j\le R$ retained nonzero digits in chronological order, positions $1=s_1<\cdots<s_j$ measured from the preceding state $x$, one has

~~~math
            \left|x+\sum_{i=1}^j c_i\beta^{-s_i}\right|
                              \le g^a\beta^{-s_j}.                    \tag{13}
~~~

For upper bounds we may drop the suffix discount and ignore restrictions across any cut. Internal gaps are at most $L$.

First take $j<R$ and $|x|\le g^b$. A single digit is impossible. With two digits of magnitudes at most two, cancellation to $O(g^b)$ requires the first to be $\pm1$, the second $\mp2$ and their gap $\ell$. Indeed the remaining differences have size $\gg g$ by the estimate preceding (12). This pair was deleted. Two digits including a three have weight $O(g^{16/5})$ and at most one gap works. In general, after fixing digits and all but the last gap there is at most one choice for that gap, since consecutive candidate last terms differ by a relative amount $\gg g$.

For $3\le j<R$ and all magnitudes at most two, fix the first $j-3$ gaps and use (12) for the last two, multiplying (13) by $\beta^{s_{j-2}}$. The weight is at most $O_R(g^j L^{j-3}g^{-1/4})$. With any magnitude three, allow all but the last gap freely, giving $O_R(g^{j+6/5} L^{j-2})$. Both bounds are $O_{a,b,R}(g^{47/20})$, even with the logarithms in $L$. These contributions are summed against $E_b$.

If $j<R$ and $|x|>g^b$, a preceding nonzero digit was followed by $d_0\ge L$ zeros. Its output $y=\beta^{-d_0}x$ has $|y|\le g^b$ since $|x|\le3R+1$. For fixed $y$, digits and internal gaps, at most one $d_0$ works since two values of $\beta^{d_0}y$ of modulus above $g^b$ differ by at least $(\beta-1)g^b$. Thus the cost against $V_b$ is $O_R(\sum_{j<R,\ j\ge1}g^j L^{j-1})\ll_{a,b,R}g^{1/2}$.

For $j=R$ apply the [large suffix estimate (11) and separation argument](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-fixed-large-number-of-nonzero-digits). Its bound $O(g^6)$ per state for $|x|\le3R+1$ holds with the alphabet extended to $\pm3$. Indeed the squared sinc integral there only needs $1\le |c_i|\le3$ to place the absolute frequencies between $g^{-1/16}$ and $g^{-a-1}$ in its high frequency range. All variable positions have weight at most $Cg$. In the separated intervals case the total variation from later selected terms is at most $48\beta^{-L}$ times the larger power at the first differing position, still smaller than the relative spacing $1-\beta^{-1}$ after including both tolerances. Taking $a>b+14$ sufficiently large for (12), then $R$ as in that estimate, proves the last term of (11) by (10).

Start at $b=4$ and iterate (11) six times, using each new $a$ as the next $b$ and writing $A$ for the final value. By (10), $E_b\le E_4\ll_A E_A+O_g(1)$ throughout and $g^6 I(1)\ll_A g^{14/3}E_A+O_g(1)$. Thus $V_A\ll_A g^{47/20} E_A+O_g(1)$. A final zero digit requires the preceding state to be in the same interval. Hence

~~~math
           (1-e^{-\omega})E_A\le1+V_A
                               \ll_A g^{47/20}E_A+O_g(1).
~~~

Since $47/20>7/3$, absorption gives $E_A=O_g(1)$ independently of $N$. This implies (8) and completes the proof of (4).

## The cost of a large doubled phase

Return to the Salem lifts. Put

~~~math
        V=\frac1m\sum_{i\lt m}e^{\mathrm i y_i},\qquad
        V_2=\frac1m\sum_{i\lt m}e^{2\mathrm i y_i},\qquad
        U=|V|,\qquad D=\Re(V_2e^{-2\mathrm i\arg V}).
~~~

Here $U$ is a scalar, and we take $\arg 0=0$. Orthogonality gives $M_k=\mathbb E U^{2k}$ through $m$. For $1\le k<m$ tilt the character law by $U^{2k}/M_k$ and denote the corresponding expectation by $\mathbb E_k$. Then

~~~math
      \mathbb E_k U^2=\frac{M_{k+1}}{M_k},\qquad
      \mathbb E_k D=b_{k+1}\frac{M_{k+1}}{M_k}\ge0
                                \quad(k+1\le q).                      \tag{14}
~~~

Indeed $D U^{2k}=\Re(V_2 V^{k-1}\overline V^{k+1})$, which imposes exactly the specified equality of two positions.

Write $v=2k/(m\tau)$. For $g\le v\le1$ we have

~~~math
        \frac{\ln M_k}{m}\ge
          \ln I_0(\tau)+\tau v(\ln v-1)-O(d\ln(4m)/m).              \tag{15}
~~~

This uses only the lower bound in the [comparison by concavity (17)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-unrestricted-coefficient-at-the-selected-length). For clarity, let $f(z)$ be the limiting log rate per site of $A_k/(k!)^2$ at $k/m\to z$ for the fixed unit. By the [smooth rate estimates](halving-a-cayley-return-by-exchanging-two-prefixes.md#recovering-a-smooth-rate-with-a-finite-error), $f$ is concave and gives this finite rate with error $O(d\ln(4m)/m)$. The function $f(z)+2z\ln(\tau/2)$ is at least $\ln I_0(\tau)$ at both endpoints

~~~math
             z_L=\frac{\tau I_0'(\tau)}{2I_0(\tau)},\qquad
             z_R=\tau/2 .
~~~

At $z_L$ take the diagonal terms with weights $(\tau/2)^{2l}/(l!)^2$ per site. Normalized by $I_0(\tau)$, these weights have mean $z_L$ and finite variance, so some coefficient of length $k/m\to z_L$ has normalized mass $\exp(-o(m))$ at fixed unit. At $z_R$ use the norm packing lower bound $\liminf m^{-1}\ln M_k\ge-g$ and $\tau-g=\ln I_0(\tau)$. Concavity and Stirling give (15) because $2z_L/\tau=g/2+O(g^2)$. This argument requires no upper estimate at a selected power.

Averaging the integrand of (4) with each $y_i$ replaced by $y_i-\phi$ over a common uniform $\phi$ can only decrease its expectation. It deletes Fourier terms with nonzero total digit, and the remaining coefficients are nonnegative. For each character, restricting the angle to within $1/m$ of $\arg V$ gives the lower bound $\exp(m(tU+sD)-O(1))/(\pi m)$ on this average. Hence

~~~math
          m^{-1}\ln\mathbb E e^{m(tU+sD)}
                        \le\ln B(t,s)+O(g^{7/3}).
~~~

Use Jensen under the tilt of (14), changing measure back inside the logarithm. We get

~~~math
  t\mathbb E_k U+s\mathbb E_k D
        \le \ln B(t,s)+\tau v\,\mathbb E_k\ln U
                                   -m^{-1}\ln M_k+O(g^{7/3}).
~~~

The set $U=0$ has zero tilted mass, and $U^{2k}\ln U$ is integrable with its continuous extension there. Substituting (15) and $\ln B(t,s)-\ln I_0(\tau)=t+s-\tau$ gives, with $d_v(u)=u-v-v\ln(u/v)\ge0$,

~~~math
   \mathbb E_k D+\frac{\tau}{s}\mathbb E_k d_v(U)
       \le \mathbb E_k U-\frac g2(1-\mathbb E_k U)
                                      +O(g^{1+2/15}).               \tag{16}
~~~

Here (3) gives the coefficient of $1-\mathbb E_k U$ and the error includes $g^{7/3}/s$. This is where the error $o(gs)$ in the pressure is used.

Write $u_k=\mathbb E_k U$. Since $\mathbb E_k D\ge0$, convexity in (16) yields $d_v(u_k)\ll g^{1/5}(u_k+v)$ for $v\ge g$. The elementary inequality

~~~math
                 d_v(u)\ge\frac{(u-v)^2}{2\max(u,v)}
~~~

follows by integrating $1-v/u$ from $v$. Thus $u_k/v=1+O(g^{1/10})$ uniformly. For $g/v\to0$ and $v\to0$, (16) and Cauchy–Schwarz now give

~~~math
            \frac{(\mathbb E_k D)^2}{\mathbb E_k U^2}
                   \le \left(1-(1-o(1))\frac{g}{2v}\right)^2
                   =1-(1-o(1))\frac gv .                             \tag{17}
~~~

## Summing the deficits

Take $j=k+1$. By (14),

~~~math
    w_j=
       \left(\frac jq\right)^2\frac{M_q}{M_{q-1}}\frac{M_{j-1}}{M_j}
                   \frac{(\mathbb E_k D)^2}{\mathbb E_k U^2}.
~~~

For $m^{3/4}\le j\le q$ the factor preceding the last fraction is at most $1+O(m^{-1/8}\sqrt{\ln m})$ by the [smooth increment comparison in (19)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-uniform-bound-down-to-short-lists). The same upper bound holds for $w_j$ over all $2\le j\le q$. Thus for $u=j/q\to0$ with $r/u\to0$, we have $j\gg mr^2\gg m^{3/4}$, $v=2(j-1)/(m\tau)\sim u$ and

~~~math
                1-w_j\ge(2-o(1))\frac ru .                            \tag{18}
~~~

For $a=(h+1)r\to0$ take $L_0=\ln(1/a)$ and sum over

~~~math
                r L_0\le j/q\le 1/((h+1)L_0).
~~~

Throughout this interval $(1-j/q)^h=1-o(1)$ and (18) holds uniformly. The sum of $1/j$ here is $L_0-2\ln L_0+o(1)$ since $qr\to\infty$. Outside the interval the possible excess over one contributes $O(m^{-1/8}\sqrt{\ln m})=o(a)$ to $(h+1)C_h$ by the right endpoint bound for the decreasing kernel. The same right endpoint bound gives at most one for the full sum with all $w_j$ replaced by one. This proves (1).

Finally use the [resolvent calculation (23)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-finite-range-of-rational-arguments). Replacing each $C_h$ by $1/(h+1)$ gives a deficit $\gg (\ln T)/T$ from $\ln2$ for $T\ge2$. For $T\le h\le2T$ the weight of $C_h$ in the difference is bounded below by a positive constant. All coefficient deficits are nonnegative by (18) of the linked note. Combining that estimate with (1) on this interval yields

~~~math
       \ln2-D_T\gg \frac{\ln T}{T}
               + b\ln(e/b),\qquad b=\min(1,Tr).
~~~

Indeed for $Tr\to0$ use (1), while for $Tr$ bounded below the earlier estimate gives a positive lower bound. Splitting at $T=1/\sqrt r$ proves (2).
