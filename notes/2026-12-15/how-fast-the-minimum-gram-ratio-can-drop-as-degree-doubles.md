# How fast the minimum Gram ratio can drop as degree doubles

A bound on the third derivative of a degree generating function would give an algorithm that reads finitely many integer Gram determinants and returns a uniform positive gap. The bound can grow as the fourth power of a logarithm. Its leading constant matters. The estimate for the full polynomial list is open.

## The series and the threshold

At stage $j\ge5$ take the monic irreducible reciprocal integer polynomials of even degree $8\le d\le 2^j$, constant term one, coefficient magnitudes at most $2^{d+1}$ and no root-of-unity quotient of distinct roots. For each polynomial write $\Delta_k$ for the coefficient Gram determinant of its first $k$ consecutive shifts, and put $R_k=\Delta_k/\Delta_{k-1}$ with $\Delta_0=1$. Define

~~~math
 u_j=\tfrac12\log\min_P R_{4^j}(P),\qquad
 a_j=u_j-u_{j+1},\qquad G(z)=\sum_{j\ge5}a_jz^j .
~~~

The lists increase, and the ratios for a fixed polynomial decrease because adding an earlier shift decreases the distance to the span of the preceding shifts. Thus $a_j\ge0$. The finite Gram comparison gives $u_j\downarrow h$, where $h$ is the infimum of the log Mahler measures on the full list. It also gives $R_k(P)\ge M(P)^2$ at every index. [List, comparison, and equivalence to the uniform inequality](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Use natural logarithms and set $`\Theta=z\,d/dz`$. If $h=0$, then

~~~math
 \limsup_{t\to\infty}
 \frac{(\Theta^3G)(e^{-1/t})}{(\log t)^4}
 \ \ge\ \frac{27}{16(\log 2)^3}.
 \tag{1}
~~~

In particular, a proved upper bound $A(\log t)^4$ from a specified $t_0\ge1$ onward, with $A<27/[16(\log 2)^3]$, gives the finite computation below. A bound $O((\log t)^{4-\eta})$ with specified constants and any $\eta>0$ qualifies. Every individual interior sample already admits an effective truncation error. Beyond $J\ge3t$ the tail of $\Theta^3G(e^{-1/t})$ is at most $u_5 J^3e^{-J/t}$, by monotonicity of the kernel and $\sum a_j\le u_5$.

An elementary special case gives a shorter stopping rule. Suppose $a_j\le C/j^4$ for every $j\ge J$, with specified $C,J$. At any such $j\ge5$, all future losses sum to at most $C/[3(j-1)^3]$ by integral comparison. Stop at the first stage for which

~~~math
                     u_j>\frac{C}{3(j-1)^3}.
~~~

The height estimate (2) ensures that such a stage exists. The difference of the two sides is a global lower bound for $h$, and all determinants used have input degree at most $2^j$. Inequality (1) allows large individual drops, since it only uses their exponentially weighted sum.

## Proof and the finite computation

Write $c=9/[4(\log 2)^3]$. Louboutin's degree estimate implies

~~~math
 u_j\ge(c-o(1))\frac{(\log j)^3}{j^3}.
 \tag{2}
~~~

Indeed the height lower bound in degree $d$ is $(9/4-o(1))(\log\log d/\log d)^3$. This expression decreases eventually. Apply it at $2^j$ to all sufficiently large degrees in the list and use the positive finite minimum at the earlier degrees. Taking the logarithm in the version stated for $M-1$ preserves the leading constant. [Voutier, introduction and discussion of Louboutin's bound](https://arxiv.org/pdf/1211.3110#page=2)

Suppose the upper bound with $A,t_0$ above holds. For $0<s<1$ set $b_4=0$, $b_j=j^{3-s}$ for $j\ge5$. The gamma integral and positivity give

~~~math
 \sum_{j\ge5} b_j a_j
 =\frac{1}{\Gamma(s)}\int_0^\infty
       (\Theta^3G)(e^{-1/t})\frac{dt}{t^{1+s}}
 \ \le\ U(s):=
 \frac{27u_5t_0^{3-s}/(3-s)+24A/s^5}{\Gamma(s)} .
 \tag{3}
~~~

Below $t_0$ use $j^3e^{-j/t}\le27t^3$ and $\sum a_j\le u_5$. Above $t_0$ use $`\int_1^\infty(\log t)^4t^{-1-s}\,dt=24/s^5`$. In particular $s^4U(s)\to24A$ as $s\downarrow0$.

At every finite $K\ge5$, interchange the nonnegative sums in $u_j-h=\sum_{i\ge j}a_i$. This gives

~~~math
 h\ \ge\ \frac{\sum_{j=5}^K (b_j-b_{j-1})u_j-U(s)}{b_K}.
 \tag{4}
~~~

The numerator becomes positive for some $s=1/m$, $m\ge2$, and some finite $K$. In fact (2) and $b_j-b_{j-1}\ge(3-s)(j-1)^{2-s}$ imply

~~~math
 \liminf_{s\downarrow0}s^4\sum_{j\ge5}(b_j-b_{j-1})u_j\ge18c .
~~~

For the last constant use $\sum_{j\ge5}j^{-1-s}(\log j)^3\sim6/s^4$, by integral comparison. Since $24A<18c$, positivity holds for a finite partial sum. Test pairs $(m,K)$ and interval precisions in order of increasing $m+K+\text{precision}$. Stop as soon as the right side of (4) admits a positive rational lower bound $\eta$. Only degrees through $2^K$ enter that comparison. Every degree on the full list then satisfies $R_{d^2}(P)\ge e^{2\eta}$. This proves (1) by contraposition and specifies how a bound with a known onset would remove the unbounded degree search.

The fourth logarithmic power cannot be lowered using (2) alone. For the scalar comparison sequence $u_j=c(\log j)^3/j^3$, the limit is zero and $j^3(u_j-u_{j+1})\sim3c(\log j)^3/j$. Summing up to $t$ gives $(3c/4)(\log t)^4$ to leading order. Exponential damping at $j/t$ changes that sum by $O((\log t)^3)$ for its leading summand, by splitting at $t$ and bounding successive intervals of length $t$ beyond it. This example concerns the information in the degree estimate. Inequality (1) places a test on the actual Gram determinants.

## A class where the estimate holds

For the distinct noncyclotomic factors of both signs of $`X^nA\pm A^*`$, with $A$ any Pisot minimal polynomial and $n\ge3$, the restricted list already attains its minimum Mahler measure at Lehmer's degree-ten polynomial. For this list $0\le u_j-h\le Cj4^{-j}$ for a fixed $C$, by evaluating the upper Gram comparison at that one polynomial and $k=4^j$. Thus $a_j\le Cj4^{-j}$ and $\Theta^3G$ is bounded at one. In this class the stronger direct calculation gives the degree counting polynomial $z^{10}+z^{18}$ at the threshold $R_{d^2}\le(61/50)^2$. Degree 18 is the actual last degree at that threshold. The unrestricted list also contains shift-one Salem constructions and polynomials with several expanding conjugates. [Exact restricted census](../2026-12-14/the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)
