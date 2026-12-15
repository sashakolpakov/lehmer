# Binary subset sums on arbitrary conjugates close to the unit circle

Let $Y_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ for an algebraic unit $x$. Fix an integer $s\ge1$. Define

~~~math
 K=1+32(s-1)^2,\qquad
 T=\left\lceil 300 s\,3^s\binom{K+s}{s}\right\rceil,\qquad
 \eta_s=T^{-(s+1)},\qquad L=KT^s .
~~~

Select any $s$ distinct conjugates $g_i$, closed under complex conjugation, with $1\le |g_i|\le e^{\eta_s}$. At every $n\ge s$, with $b=\lfloor n/s\rfloor$,

~~~math
 Y_n(x)\ \ge\ c_s\prod_{i=1}^s\left(\sum_{j=0}^{b-1}|g_i|^{sj}\right),
 \qquad \log(1/c_s)=O\big(s^4\log(s+1)\big).                     \tag{1}
~~~

The constants depend only on $s$. The angles can be arbitrarily close and may satisfy any multiplicative relations. In particular, splitting the selected dimensions into $s-k$ expanding dimensions with product of moduli $m$ and $k$ other noncontracting dimensions gives, for $n\ge2s$,

~~~math
 \log Y_n(x)\ge n\log m+k\log(n/(2s))-O\big(s^4\log(s+1)\big).
~~~

Indeed the last term of each of the first $s-k$ sums yields at least $m^{n-2s}$ in total. Each remaining sum is at least $b$. The same power of $x$ is used in all coordinates with the same binary digit.

## A rational interpolation polynomial

Set $t_j=1+32j^2$ for $0\le j<s$ and let $a_j=\prod_{i\ne j}t_i/(t_i-t_j)$. Interpolation gives $f(0)=\sum_j a_j f(t_j)$ for every polynomial of degree less than $s$. Apply this to the falling factorials of orders zero to $s-1$. Thus

~~~math
 \Phi(z)=1-\sum_{j=0}^{s-1}a_j z^{t_j}=(1-z)^s H(z).
~~~

In the coefficient norm $`\|F\|_1=\sum_j|[z^j]F|`$, one has $\sum_j |a_j|<5/4$. In fact $|a_0|\le e^{2/32}$ since $\sum_{j\ge1} j^{-2}<2$. For $j\ge1$ and $h=s-1$, use

~~~math
 \prod_{1\le i\le h,\ i\ne j}\frac{i^2}{|i^2-j^2|}
 =\frac{2(h!)^2}{(h-j)!(h+j)!}\le2.
~~~

The factor from $t_0$ in $|a_j|$ is $1/(32j^2)$. It follows that the total coefficient norm of the taps is at most $e^{1/16}(1+4/32)<5/4$. Expanding $(1-z)^{-s}$ to degree $K$ gives $`\|H\|_1\le3\binom{K+s}{s}`$. The use of interpolation at quadratically spaced integers for a stable binary filter comes from one-bit sigma-delta quantization. [Deift, Güntürk and Krahmer](https://arxiv.org/abs/1001.5079)

## Moving the zeros simultaneously

Partition the torus of $s$ arguments into $T^s$ equal boxes. Two of the $T^s+1$ successive multiples of the argument vector occupy the same box. Their difference gives $1\le q\le T^s$ with $|e^{iq\arg g_i}-1|\le2\pi/T$ for every $i$. Since $q\eta_s\le1/T$, also $|g_i^q-1|<10/T$ and $|g_i^q|<2$. Form the real polynomial

~~~math
 Q(z)=H(z^q)\prod_{i=1}^s(1-g_i^q z^q).
~~~

It has constant coefficient one, degree at most $L$, and a zero at each $1/g_i$. A telescoping product bounds $`\|Q-\Phi(z^q)\|_1`$ by $`\|H\|_1 s3^{s-1}10/T<1/4`$. Hence $`\|Q-1\|_1<3/2`$. The strict margin permits binary rounding of every word with real digits in $[-1/2,1/2]$ simultaneously in these $s$ dimensions. [Binary rounding and the volume of the projected words](uniform-binary-rounding-and-volume-for-companion-blocks.md)

For explicit constants in (1), take $`E=3e\,2^s\binom{L+s-1}{s}`$ and $c_s=(4\sqrt{s}E)^{-s}$. Indeed $L\eta_s=K/T\le1$, so this $E$ bounds the error at the end of the rounding. The companion-block volume estimate gives (1) with these constants. The binomial bound $\binom{K+s}{s}\le(e(K+s)/s)^s$ yields $\log T=O(s\log(s+1))$, $\log L=O(s^2\log(s+1))$, and the asserted estimate on $c_s$.

For a reciprocal unit, at least half of its conjugates have modulus at least one. If its largest conjugate modulus tends to one and its degree tends to infinity, the number of dimensions to which (1) can be applied tends to infinity as well. For a fixed $s$, (1) yields exponential growth in the product of the selected expanding moduli, with polynomial growth from the remaining dimensions. A degree-independent positive exponential rate for a sequence on which every such product tends to one remains open.
