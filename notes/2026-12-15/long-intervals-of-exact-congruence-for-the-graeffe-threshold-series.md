# Long intervals of exact congruence for the Graeffe threshold series

There are arbitrarily large $X$ for which the actual Graeffe threshold bits on the entire interval $[X,X^{\sqrt[3]{31}}]$ are the indicator of two residue classes modulo a single power of 31. On these intervals one classical weight-two Eisenstein series approximates the infinite threshold Lambert series, simultaneously on full circles at every scale from $X$ to $X^{\sqrt[3]{31}}$. These statements hold whether the infimum of the logarithmic measures is positive or zero.

Let $G_m=\min_P2^{\deg P}L(P^{[m]})$ over monic irreducible integer polynomials of nontorsion units. Here $L$ is the sum of the absolute coefficients, and $P^{[m]}$ raises the roots to the $m$th power with multiplicities. Use the bits, Lambert series and normalized diamond measures of the [fixed-arc construction](reading-a-positive-graeffe-gap-from-one-fixed-arc-of-the-diamond-spectrum.md):

~~~math
 b_m=\frac{\log_2 G_m}{m},\qquad e_m=\mathbf1_{31\nmid m}\mathbf1_{b_m\ge |m^2-1|_{31}},
 \qquad L_*(q)=\sum_{m\ge1}e_m\frac{mq^m}{1-q^m}.
~~~

## Counting the intervals

Fix $1<\rho\le31^{1/3}$ and $B>0$. Call $k\ge2$ good if there is a power $Q=31^r$, $r\ge1$, such that

~~~math
   e_m=\mathbf1_{m\equiv\pm1\pmod Q}
       \qquad\left(2^k k^{-B}\le m\le 2^{\rho k} k^B\right).             \tag{1}
~~~

One can take $Q\ll(k/\ln k)^3$. Writing $\kappa=3\ln\rho/\ln31$, the good indices satisfy

~~~math
     \sum_{\substack{2\le k\le K\\ k\ {\rm good}}}\frac1k
       \ge (1-\kappa)\ln K+\kappa\ln\ln K-O_{B,\rho}(1).                 \tag{2}
~~~

Consequently the good indices have positive lower logarithmic density when $\rho<31^{1/3}$. At the endpoint their harmonic sum still diverges.

To prove this, put $\beta_l=b_{2^l}$. If a degree-$d$ unit wins at width $m$ and has logarithmic measure $u$ in bits, then $b_m\ge u+d/m$ and $b_n\le u+2d/n$. Hence $b_n\le b_m$ for $n\ge2m$. In particular $\beta_l$ decreases weakly and

~~~math
              \beta_{l+2}\le b_m\le\beta_{l-1}
              \qquad(2^l\le m<2^{l+1},\ l\ge1).
~~~

Eventually $\beta_l<1$, since $b_m$ tends to the infimum and the golden ratio has logarithmic measure in bits below one. Define $r_l$ there as the least positive integer with $31^{-r_l}\le\beta_l$. The lower bound $\beta_l\gg(\ln l/l)^3$ gives

~~~math
          r_l\le\frac{3}{\ln31}(\ln l-\ln\ln l)+O(1).                  \tag{3}
~~~

This estimate uses the actual score and the degree bound for a minimizing polynomial. [Score inequalities and Voutier estimate](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

The nondecreasing integers $r_l$ change at most $r_L+O(1)$ times up to $l=L$. When $r_{l-1}=r_{l+2}$, the entire dyadic block has the same residue-pair indicator. Thus it suffices for (1) that $r_l$ stay constant from $k-B\log_2 k-3$ to $\rho k+B\log_2 k+3$, rounding outward. A change at index $u$ can exclude only $k$ between $u/\rho-O_{B,\rho}(\ln u)$ and $u+O_{B,\rho}(\ln u)$. Their harmonic sum is at most $\ln\rho+O_{B,\rho}((\ln u)/u)$. The errors summed over all changes are finite: by (3) the $i$th change occurs at $u\gg31^{i/3}$. For $k\le K$ one need only count changes up to $\rho K+O_B(\ln K)$. Subtracting their total cost from the unrestricted harmonic sum proves (2). At the retained indices $r=r_k$ works, with the claimed modulus bound by (3).

## A single Eisenstein series throughout each interval

Fix $A>0$ and take $B>A+5$. On the good indices just constructed, let $E_Q$ be the weight-two Eisenstein series on $\Gamma_1(Q)$ associated to the even unit weight $\mathbf1_{m\equiv\pm1\bmod Q}$. Its positive-degree terms are the corresponding Lambert series. Uniformly for every $2^k\le T\le2^{\rho k}$ one has

~~~math
 \sup_{|q|=e^{-1/T}}|L_*(q)-E_Q(q)|\ll_{A,B} k^{-A}\frac{T^2}{Q},
 \qquad \frac{Q}{T^2}L_*(e^{-1/T})=2\zeta(2)+O_{A,B}(k^{-A}).           \tag{4}
~~~

Indeed let $H=2^k k^{-B}$, $U=2^{\rho k}k^B$. The absolute radial contribution of all differing indices $m<H$ is at most $TH$, since $m/(e^{m/T}-1)\le T$. Those with $m>U$ contribute $O(T^2(1+U/T)e^{-U/T})$ and $U/T\ge k^B$. The constant of $E_Q$ is $-QB_2(1/Q)/2=O(Q)$ with $B_2(v)=v^2-v+1/6$. Combining these estimates with $Q\ll k^3$ proves the full-circle bound. For the radial value write $K(v)=v/(e^v-1)$ with $K(0)=1$. Its sum over a single positive arithmetic progression of step $Q/T$ differs from $(T/Q)\int_0^\infty K(v)\,dv$ by at most one, by monotonicity. The integral is $\zeta(2)$ by geometric expansion, and each of the two classes contributes $T$ times such a sum. This proves (4). [Eisenstein normalization](the-diamond-operator-at-32-on-eisenstein-series-for-the-first-drop.md#the-scores-and-the-modular-forms)

## Peaks at rational angles near the square-root scale

Take $2<\rho\le31^{1/3}$, $A>0$, $B>A+5$ and the same good indices. For $2^{2k}\le T\le2^{\rho k}$, every reduced fraction $a/d$ with $1\le d\le\sqrt{T/(Q\ln T)}$ satisfies, simultaneously,

~~~math
 \frac{Qd^2}{T^2}L_*\!\left(e^{2\pi ia/d-1/T}\right)
   =2\pi^2 g^2B_2(\{a/g\})+O_{A,B}(k^{-A}),
 \qquad g=\gcd(d,Q).                                                     \tag{5}
~~~

The absolute value of the leading term is at least $\pi^2/3$. In fact $6g^2B_2(\{a/g\})$ is an integer, and the two roots of $B_2$ are irrational. In particular **every root of unity is a singularity of the actual infinite series, and the unit circle is its natural boundary**, with or without a positive gap. For fixed $d$, take any unbounded sequence of the good indices and $T=2^{2k}$. Then (5) gives unbounded radial values of order at least $T^2/(Qd^2)$ with $Q\ll k^3$. The roots of unity are dense.

For the estimate set $e(v)=e^{2\pi iv}$. In the Lambert series of the periodic indicator, expand the geometric denominator with dilation index $l\ge1$. The coefficient $\mathbf1_{m\equiv\pm1\bmod Q}\,e(alm/d)$ is periodic in $m$ with period $dQ/g$. Its mean $\mu_l$ is zero unless $d/g\mid l$. Otherwise the mean is $2\cos(2\pi al/d)/Q$. The partial sums after subtracting the mean are $O(d/g)$, since a full period has only $2d/g$ supported residues. Summation by parts against $m e^{-lm/T}$ gives an error $O(dT/l)$ for $l\le T$, by the total variation of this weight. Also $\sum_{m\ge1}m e^{-lm/T}=T^2/l^2+O(1)$ for $l\le T$. The original terms with $l>T$ contribute $O(T)$ in absolute value by summing the exponentials, and $T^2\sum_{l>T}|\mu_l|/l^2=O(T)$. Thus the periodic Lambert series at this angle equals

~~~math
 T^2\sum_{l\ge1}\frac{\mu_l}{l^2}+O(dT\ln(2T))
    =\frac{2\pi^2 T^2g^2}{Qd^2}B_2(\{a/g\})+O(dT\ln(2T)),
~~~

by the cosine Fourier series of $B_2$. [Bernoulli polynomial Fourier expansion](https://dlmf.nist.gov/24.8#E1)

This identifies the cusp constant for each fixed $a/d,Q$ by taking $T\to\infty$. To control the error as $d$ grows, choose $\gamma\in\mathrm{SL}_2(\mathbb Z)$ with first column $(a,d)$ and bottom right entry $b$ of absolute value at most $d$. The form $F=E_Q|_2\gamma$ is holomorphic at infinity and is periodic with period $Q$, since $\Gamma(Q)$ is normal. Take a representative $0\le a<d$. On $w=v+i$ with $0\le v\le Q$, the bound $E_Q(z)\ll Q+(\operatorname{Im}z)^{-2}$ follows by summing the absolute Lambert terms. Since $\operatorname{Im}(\gamma w)=|dw+b|^{-2}$, it follows that $|F(w)|\ll Q+d^2(Q+2)^2$. Each positive Fourier coefficient of $F$ at index $n$ is thus at most this bound times $e^{2\pi n/Q}$. For $z=a/d+i/(2\pi T)$, the inverse transform gives $w=-b/d+2\pi i T/d^2$ and $(dw+b)^2=-(2\pi T/d)^2$. Consequently after normalization by $Qd^2/T^2$, the error in retaining only the cusp constant is

~~~math
    O\!\left(Q\bigl(Q+d^2(Q+2)^2\bigr)
           \exp\!\left(-\frac{4\pi^2 T}{Qd^2}+\frac{2\pi}{Q}\right)\right).
~~~

Here the first Fourier term dominates the geometric upper bound since $T/(Qd^2)\ge\ln T$. The error is $O_A(k^{-A})$ throughout the stated range. Removing the constant of $E_Q$ at infinity also costs $O_A(k^{-A})$ after normalization.

For the actual bits put $H=2^k k^{-B}\le\sqrt T k^{-B}$. In the lower discarded interval multiples of $d$ contribute at most $TH/d$. At every other $m$ the absolute value of the denominator is $\gg\|am/d\|_{\mathbb R/\mathbb Z}$, since $|1-r e(v)|\ge |1-e(v)|/2$ for $0\le r\le1$. In each block of $d$ integers the reciprocals of the nonzero distances sum to $O(d\ln(2d))$. Bounding the numerators by $H$ gives a total error

~~~math
               O\bigl(TH/d+H(H+d)\ln(2d)\bigr).
~~~

Multiplying by $Qd^2/T^2$, using $d\le\sqrt T$, gives $O(Qk^{-B}\ln(2T))=O_A(k^{-A})$. The upper tail $O(T^2(1+k^B)e^{-k^B})$ satisfies the same normalized estimate because $\ln T\ll k$. This proves (5). In the zero-gap case the zero-density upper bound gives $|L_*(e^{2\pi ia/d-1/T})|=o(T^2)$ at every angle. At each rational angle (5) also gives growth faster than $T$ along the stated scales. This excludes a radial expansion with any finite Laurent principal part in integer powers there. [Zero-density upper bound](reading-a-positive-graeffe-gap-from-one-fixed-arc-of-the-diamond-spectrum.md#modularity-of-the-infinite-threshold-series)

## Positive angular excess on almost every level

The normalized diamond measure $\nu_j$ is obtained at $N=31^j$ from the reflected bits $e_{|m|}$ at centered unit representatives $|m|\le N/2$. For each unit character $\chi$ place its squared Fourier coefficient at $\chi(32)$, and normalize by the squared norm of the weight. For every fixed $A>0$, apart from $O_A((\ln(J+2))^2)$ indices $j\le J$, the following holds with $Q=31^{r_k}$, $k=\lfloor\log_2(N/2)\rfloor$ and $D=Q/31$:

~~~math
       \left\|\nu_j-\frac1D\sum_{z^D=1}\delta_z\right\|_{\rm TV}
         \ll_A j^{-A},\qquad
       \nu_j(\{|\arg z|<\pi/3\})-\tfrac13
         =\frac{2}{3D}+O_A(j^{-A}).                                      \tag{6}
~~~

In particular the excess is positive and $\gg(\ln j/j)^3$ on this density-one set when $A>3$. The lower bound depends on the level. Proving a positive constant on an unbounded subsequence would give the positive gap.

For the proof, exclude $k$ within $C_A\log_2(k+2)+5$ of any change of $r_l$, with $C_A>2A+5$. With $k\asymp j$, there are $O(\ln(J+2))$ changes and each can remove $O_A(\ln(J+2))$ levels. All remaining signed representatives with $N j^{-C_A}\ll |m|\le N/2$ have precisely the $\pm1\bmod Q$ indicator, by the dyadic block inequality. More explicitly, the lower cutoff can be chosen as $c_A N j^{-C_A}$ with a fixed $c_A>0$. The two indicator vectors thus differ at $O_A(N j^{-C_A})$ entries. The exact indicator has $2N/Q$ entries for large $j$ since $Q\ll j^3<N$. After normalization to unit Euclidean norm the vector difference is $O_A((Qj^{-C_A})^{1/2})$. Plancherel and Cauchy–Schwarz give at most the same order of error in total variation for the measures of squared Fourier coefficients, also after grouping equal diamond eigenvalues.

For the exact indicator, multiplication by $32^t$ preserves its two classes exactly when $D\mid t$, and otherwise moves them off themselves. Its normalized Fourier moments therefore give the uniform measure on the $D$th roots. Since $D\equiv1\pmod6$, exactly $(D+2)/3$ of those roots are in the specified arc. This proves (6). [Order of 32 and the arc count](reading-a-positive-graeffe-gap-from-one-fixed-arc-of-the-diamond-spectrum.md#a-single-fixed-arc)
