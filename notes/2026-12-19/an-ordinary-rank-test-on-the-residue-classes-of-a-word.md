# An ordinary rank test on the residue classes of a word

Take a binary word and divide its positions into $q$ arithmetic progressions. Apply a matrix to the $q$ partial sums. We show that if uniform growth fails, many primes $q$ must make the log number of outputs proportional to the rank, with error $o(Q)$ on the **entire** matrix, where $Q$ is the original two-block loss. This holds for every matrix in the test at once. The entries can be polynomial expressions in the multiplier and the result also controls the number of signed inputs giving zero.

## A test on ordinary subset sums

Let $p$ have bit length $n=2^j$ and let $y$ have order at least $n$ modulo $p$. Write $B$ for the binary sums on $1,y,\ldots,y^{n-1}$, and set

~~~math
       S=\ln|B|,\qquad Q=2S-\ln|B+y^n B|,\qquad
           \rho=S/n,\qquad T=\ln(1/\rho).
~~~

Take $Q>0$ and $T$ sufficiently large. Use

~~~math
  m=\lfloor e^{\sqrt{\ln T}}\rfloor,\qquad
          M=\left\lfloor\frac{T}{(\ln T)^2}\right\rfloor,\qquad
          \mathcal P=\{q\ {\rm prime}:m\lt q\le M\}.
~~~

For $q\in\mathcal P$ take any rectangular integer polynomial matrix $A(X)$ with $q$ columns and between one and $q$ rows, of rank $r$ over $\mathbb Q(X)$. In every entry allow degree at most $\lfloor n/j^6\rfloor$ and sum of absolute coefficients at most $\exp(\rho^{-1/4})$. In particular all matrices with entries $-1,0,1$ are allowed. Use the column of partial sums

~~~math
       x_a(b)=\sum_{\substack{0\le k\lt n\\ k\equiv a\bmod q}} b_k y^k
                              \quad(0\le a\lt q).
~~~

Let $L_q(A)$ count logarithmically the distinct values of $A(y)x(b)$ with binary digits. Let $K_q(A)$ count logarithmically the distinct columns $x(b)$ with signed digits $-1,0,1$ for which $A(y)x(b)=0$. Both counts take place in the original prime field. Define

~~~math
  E_q=\max_A\max\{|L_q(A)-rS|,\ |K_q(A)-(q-r)S|\}.
~~~

**Theorem 1.** If uniform exponential growth fails, there is a sequence of [near-minimizers at the original primes](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) with $\rho\to0$ satisfying

~~~math
                   \boxed{\displaystyle
                   \sum_{q\in\mathcal P}\frac{E_q}{q}
                                      \le (1+o(1))Q .}                \tag{1}
~~~

In particular for some prime $q$ in the indicated interval, all the matrices satisfy

~~~math
       L_q(A)=r S+O(Q/\ln\ln T),\qquad
       K_q(A)=(q-r)S+O(Q/\ln\ln T).                                  \tag{2}
~~~

The cost in (1) is for a maximum taken **separately** at each prime. For any fixed $\epsilon>0$ the primes at which even one error is at least $\epsilon Q$ have sum of reciprocals at most $(1+o(1))/\epsilon$. The whole interval has sum of reciprocals at least $\frac12\ln\ln T-O(1)$. Indeed $\sum_{q\le z,\ q\ {\rm prime}}1/q=\ln\ln z+O(1)$ follows by taking logs of the Euler product. For the lower bound use the harmonic sum through $z$. For the upper bound shift the exponent to $1+1/\ln z$, bounding the new product by $1+\ln z$ and the log change by $O(1)$ using $\sum_{q\le z,\ q\ {\rm prime}}(\ln q)/q\ll\ln z$ by dyadic summation of [the elementary prime count](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Thus (2) follows from (1).

## Simultaneous lists of strides

For $I\subseteq[1,m]$ nonempty, put $s=|I|$ and $S_I=V_n(I)$, where $V_w(I)$ is the log number of tuples of evaluations at the $y^i$ for $i\in I$ of the same binary polynomial of length $w$. Use partial sums $x_{a,i}$ as above with $y^i$ in place of $y$, always with the same digits. Apply $A(y^i)$ to column $i$ for every $i$. Write $L_{q,I}(A)$ for the log count of output arrays with binary digits and $K_{q,I}(A)$ for the log count of distinct signed input arrays annihilated in every column. Define

~~~math
  E_q^*=\max_{I,A}\frac1s
     \max\{|L_{q,I}(A)-rS_I|,\ |K_{q,I}(A)-(q-r)S_I|\}.
~~~

**Theorem 2.** The bound (1) holds with $`E_q^*`$ in place of $E_q$. More precisely put

~~~math
       D_q(I)=S_I-V_{\lceil n/q\rceil}(qI),\qquad
                 D_q^*=\max_I D_q(I)/|I| .
~~~

This is the loss on keeping only the positions divisible by $q$. Then on the same sequence,

~~~math
 \boxed{\displaystyle
     \sum_{q\in\mathcal P}D_q^*\le (1+o(1))Q,\qquad
       D_q^*\le E_q^*/q\le D_q^*+O(Q\ln T/T).}                       \tag{3}
~~~

The identity matrix gives the lower comparison, since the $q$ rows come from independent words and each row has log count at most $V_{\lceil n/q\rceil}(qI)$.

## Paying for all the prime losses together

We need absolute errors small enough to sum over $\mathcal P$. Throughout use the [lift and parameters (6)](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#the-polynomials-for-the-projections) with $P_i$ the minimal polynomial of $\beta^i$, $d=\deg P_1$ and $H=\ln M(P_1)$. Here $Q,\rho,T$ are at $y$ itself. They are asymptotic to the corresponding parameters at the exact minimum. For $J\subseteq[1,mM]$ put $`P_J^*=\prod_{i\in J}P_i`$, $h_J=H\sum_{i\in J}i$, and use $E_D(w)$ for the log volume of $w$ coefficient shifts minus $w\ln M(D)$.

The [full-mode calculation (12)](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#reading-the-cost-from-ordinary-dilations) with the errors of Proposition 3 gives

~~~math
              D_q(I)=E_{P_I^*}(n)-E_{P_{qI}^*}(n)
                                            +O(sQ\ln T/T).            \tag{4}
~~~

Indeed apply (7) there with one mode, then with all $q$ modes and divide by $q$. The two linear terms agree and the radial terms cancel. The latter determinant splits into $q$ shift volumes of $`P_{qI}^*`$ at widths within one of $n/q$. Restoring width $n$ after division costs $O(sQ(1+\ln q)/T)$. Using the longest residue class instead of the mean costs at most $\ln 2$, absorbed by $Q\gg n(\ln j)^3/j^4$ from the selection.

Take the optimizing density $v$ for $P_1$ at width $n$, and $Z_i$ its pushforward by multiplication by $i$ in turns. The [single-density comparison (8)](one-distribution-of-divisors-and-ratios-for-every-sparse-list.md#using-just-one-angular-density) gives, for $|J|=s$,

~~~math
             E_{P_J^*}(n)=\tfrac12\left\|\sum_{i\in J} Z_i\right\|^2
                                         +O(sQ\ln T/T).
~~~

To keep the stated error, the upper test is at $\lfloor n/(2mM)\rfloor$ with cost $O(sQ/T)$ and the lower at $sn$ with cost $`O(sd\,s mM Q/(nT))`$. The width comparison costs $O(sQ(1+\ln(smM))/T+sd)$ and $mM\le T^2$ eventually. Thus the [finite angular identity (10)–(12)](a-uniform-divisor-law-for-growing-lists-of-powers.md#nonnegative-coefficients-at-finite-width) with this same $v$ gives nonnegative numbers $c_{ab}$ on $2\le a\le K=\lfloor\rho^{-1/4}\rfloor$, $1\le b\le a$, satisfying

~~~math
 \begin{aligned}
 E_{P_J^*}(n)
   &=\tfrac s2\|v\|^2-Q\sum_{a,b}c_{ab} N_{ab}(J)+O(sQ\ln T/T),
 \\ N_{ab}(J)&=\#\{t\in\mathbb Z_{\ge1}:at,bt\in J\},
 \\ \sum_{a,b}c_{ab}\sum_{t\ge1} z_{at}z_{bt}
   &\le (1+o(1))\sum_i z_i^2 .
 \end{aligned}                                                       \tag{5}
~~~

The last inequality is for every nonnegative vector supported through $K$. Use the symmetrized entries in that identity, normalized with $Q$ at $y$. This choice of denominator is exact in the first line. Only the last inequality uses $`\|v\|^2/(2Q)\le1+o(1)`$. The discarded term in the first line costs $O(sK^2d(H+Q/(nT)))=o(sQ/T)$ since $d\ll Q\rho^{1/3}/T$. All degree and potential estimates used in the identity hold at these indices by (6) of the Fourier projection note, even with the asymptotically equivalent rate used here.

Only entries with $a=qa_0$, $b=qb_0$, $1\le b_0\le a_0\le m$, can give a nonzero difference $N_{ab}(qI)-N_{ab}(I)$. Indeed copies with $q\mid t$ correspond exactly to those in $I$. Every other copy in $qI$ requires $q\mid a,b$ by primality. The resulting triangles for different $q$ are disjoint since each $q>m$.

For clarity we bound their total mass by a single vector in (5). Let $k=\lceil(\ln T)^{3/4}\rceil$. Use the indicator of all products of the primes through $M$, each with exponent between zero and $k$. The log of each product is at most $k M\ln M=o(T)$ so the vector is supported through $K$. For every entry of the indicated triangles the normalized overlap is

~~~math
     \frac{\sum_t z_{at}z_{bt}}{\sum_i z_i^2}
        =\prod_{p\le M,\ p\ {\rm prime}}
               \left(1-\frac{\max(v_p(a),v_p(b))}{k+1}\right)
        \ge 1-\frac{1+2\log_2 m}{k+1}=1-o(1).
~~~

Here $v_p$ is the prime valuation and $\max(v_p(a),v_p(b))\le k$ eventually. By (5) the total mass of these triangles is at most $1+o(1)$. Equations (4)–(5) prove the first part of (3), since each difference of counts lies in $[0,s]$ and $M\ln T/T=o(1)$.

## Why every matrix can use the same estimate

Write $\ell=\lfloor n/j^6\rfloor$. Every nonzero minor over $\mathbb Q(X)$ remains nonzero on evaluation at each $y^i$, $1\le i\le m$. In fact $d\gg Q/\ln n$ by the [embedding estimate at the near-minimum](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions), so $q\ell<d$ by the lower bound on $Q$ and $T=O(\ln j)$. The minor has degree at most $q\ell$ and the unit $\beta^i$ has degree $d$. At that unit its value has absolute norm of log at most

~~~math
             d(\ln(q!)+q\rho^{-1/4})+q\ell mH=o(n)
~~~

by $d\ll Q\rho^{1/3}/T$, so it survives reduction. Vanishing minors remain zero as polynomial identities. In particular one can choose the same pivot rows and columns throughout the list.

Every output row on binary inputs has at most

~~~math
                        \exp(S_I+O(sQ\ln T/T))                         \tag{6}
~~~

possible tuples. Indeed it is the evaluation of one polynomial of length at most $n+\ell$ with integer coefficients bounded by $q\exp(\rho^{-1/4})$. Use the remainder modulo $`P_I^*`$ for an upper bound. The cell argument and radial formula of [Proposition 3](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#counts-for-unions-of-rotations) give this directly. In detail take the ordinary projection off fitting multiples of $`P_I^*`$ at $n+\ell$. Its log determinant term is at most $`(n+\ell)h_I+E_{P_I^*}(n+\ell)`$. Its radial term at width $n$ is $sU_0+O(sd\ln(2sm))$ with the notation there, increasing by at most $O(sd)$ on changing the width. The error in the [volume bound (7)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) is $O(sd(1+\ln(1+O(Q/d))))$. The larger alphabet adds at most $O(sd(\ln(2q)+\rho^{-1/4}))$ by multiplying the side of the containing cube. The width change in the shift excess costs $O(sQ/T)$ by the width estimate, and $\ell h_I\ll sQ/T$ since $Q\gg S/(j(\ln j)^2)$ and $m=j^{o(1)}$. Comparing with (7) of Proposition 3 at one mode proves (6). The same upper bound applies to each separate signed input row.

Each residue row on binary inputs has log count between $S_I-D_q(I)-\ln 2$ and $S_I-D_q(I)$. For the image lower bound, keep just the $r$ pivot columns of the matrix as nonzero input rows. All these choices are recovered. For the upper bound the $r$ pivot output rows determine the others, so (6) gives

~~~math
          r(S_I-D_q(I)-\ln 2)\le L_{q,I}(A)
                        \le r(S_I+O(sQ\ln T/T)).
~~~

For signed inputs giving zero, the $q-r$ free rows determine the others. Conversely take differences from one fixed input in a largest fiber of the binary map on distinct arrays. Hence

~~~math
     q(S_I-D_q(I)-\ln 2)-L_{q,I}(A)
           \le K_{q,I}(A)\le(q-r)(S_I+O(sQ\ln T/T)).
~~~

These estimates prove the second comparison in (3). Summing after division by $q$ proves both theorems.

## Independent additions in the original binary set

There are two consequences in the original prime field. Take a prime $q$ as in (2), so in particular $`q D_q(\{1\})=O(Q/\ln\ln T)`$ by the identity matrix. Write $B_a$ for the binary sums at positions congruent to $a$ modulo $q$ and use dots for scalar multiplication of sets.

**Prescribed small dilates.** For any $q-1$ scalars $\lambda_a=F_a(y)/G_a(y)$ with numerator and denominator within the entry bounds of the test and denominators nonzero at $y$, put $\lambda_0=1$. There are $C\subseteq B_0$ and translations $z_a$ with

~~~math
    \ln|C|\ge S-O(Q/\ln\ln T),\qquad
           z_a+\lambda_a\cdot C\subseteq B_a\quad(0\le a\lt q).
~~~

Indeed apply (2) to the $q-1$ equations with left sides $G_a(y)x_a-F_a(y)x_0$. The log count of all input columns is $qS-O(Q/\ln\ln T)$ by (2) for the identity matrix. A largest fiber has at least the required size and $x_0$ determines the other coordinates in it. Each member of $C$ admits a fixed binary realization of its translated dilate on each indicated mask. The choices of members in different masks can then be made independently.

One can also use scalars generated recursively by the permitted polynomials. For example put $k=(q-1)/2$. Impose the $q-1$ rows

~~~math
 \begin{aligned}
    x_{2h+1}+x_{2h}&\quad (0\le h\lt k),
    \\ x_{2h+2}-2x_{2h}&\quad (0\le h\lt k-1),
    \\ x_{q-1}& .
 \end{aligned}
~~~

In a largest fiber, the coefficients of $x_0$ are the successive pairs $2^h,-2^h$ and one zero. Thus with a single center $z$ and a set $C$ of the same guaranteed log size,

~~~math
          z+\sum_{h=0}^{k-1}2^h\cdot(C-C)\ \subseteq\ B .
~~~

In particular for every nonzero $c\in C-C$ there is a progression centered at $z$ with step $c$ of length $2^{k+1}-1$. Use either $c$, $-c$ or zero at each paired slot. This length is below $p$.

**Independent shifts through the whole word.** There is a single set $D\subseteq\mathbb F_p$ containing zero, with

~~~math
       \ln |D|=Q+O(Q/\ln\ln T),
~~~

such that for every choice of $q$ integers $0\le t_a\le n$ and signs $\epsilon_a=\pm1$, there are translations $z_a$ with

~~~math
   z_a+\epsilon_a y^{t_a}\cdot D\subseteq B_a,\qquad
   \sum_{a=0}^{q-1} z_a+\sum_{a=0}^{q-1}\epsilon_a y^{t_a}\cdot D
                                      \ \subseteq\ B .                 \tag{7}
~~~

The translations can depend on the shifts and signs. Each sum of sets permits arbitrary independent choices. In particular taking both signs at the same shift gives a translated sum of $\lfloor q/2\rfloor$ independently prescribed dilates of $D-D$ inside $B$.

To see this put $w=n/2$ and $`S_w=V_w(\{1\})`$. Apply Proposition 3 of the Fourier projection note also at width $w$. All estimates there hold on changing the width by this factor of two. In the test excluding extra nontorsion factors, concatenate two words to reach $n$. The determinant comparison to width $n$ costs $O(aQ/T)$ by the same width bound and the radial change is $O(ad)$ in the notation of that proof. Therefore

~~~math
   2S_w-S=Q+O(Q\ln T/T),\qquad
   S_w-V_{\lceil w/q\rceil}(\{q\})
                      =D_q(\{1\})+O(Q\ln T/T).
~~~

For the first formula use widths $w,n,2n$ for the singleton, with the same estimates at $2n$ by the original norm test. For the second use (4) at width $w$, restoring both excesses to width $n$. For signed digits the log count at $w$ is at most $S_w+O(Q\ln T/T)$ by the same projection estimate.

Use the two intervals $[w,n)$ and $[n,n+w)$ and split **each** by the absolute position modulo $q$. The $2q$ separate binary values have joint log count at least $2q S_w-O(Q/\ln\ln T)$ by the last display and $q\le M$. In each interval record the differences of the other $q-1$ values from one reference value. Also record the difference between the two reference values. The first $2q-2$ records each have log count at most $S_w+O(Q\ln T/T)$ since the signed values use only their interval. The last one costs at most $S+O(Q\ln T/T)$ since the combined interval has width $n$. A largest fiber has log size at least

~~~math
          2 S_w-S-O(Q/\ln\ln T)\ge Q-O(Q/\ln\ln T).
~~~

In that fiber all $2q$ readings vary by the same amount. Subtract a fixed column of readings, take the common differences and multiply by $y^{-n}$ to obtain $D$, thinning if necessary and keeping zero.

For any $0\le t\le n$, shift the original positions by $t-n$. If $t\le w$ the second interval now fits inside $[0,n)$, and if $t\ge w$ the first does. Every required residue class is available in either interval, with a fixed translating value from the original column. Thus a translate of $y^t\cdot D$ fits on any prescribed residue class. Complementing its bits gives the negative sign. Assigning one class to each input proves (7).

## What would prove uniform growth

At each $n=2^j$ let $`S_*`$ be the least $S$ over the $n$-bit primes and multipliers of order at least $n$. It suffices to prove that for some fixed $\eta,\epsilon>0$, at every sufficiently large $j$ and every such pair with

~~~math
       0\le S-S_*\le Q/10,\qquad
       \frac{S}{j(\ln j)^3}\le Q\le\frac{S\ln j}j,\qquad \rho\le\eta,
~~~

one can choose one matrix for each $q\in\mathcal P$ giving an error at least $\epsilon Q$ in either count. The matrices can depend on $q$. It is enough even to succeed on a collection of primes with sum of reciprocals exceeding $2/\epsilon$. The same conclusions hold using the errors divided by $|I|$ in Theorem 2. Indeed the near-minimizers in (1) satisfy all three restrictions. No such choice of matrices has been established.
