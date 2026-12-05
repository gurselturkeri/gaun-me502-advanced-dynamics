# ME 502 Advanced Dynamics: ödev ve örnek çözümleri

Gaziantep Üniversitesi, ME 502 Advanced Dynamics (Dr. S. Kapucu) dersi için çözümler. Çözümler denklemleriyle bu dosyada; MATLAB kodları ve şekiller ilgili klasörlerde.

## İçindekiler

| Bölüm | Konu | Yöntemler | Klasör |
|---|---|---|---|
| [Örnek 3](#örnek-3-yaylı-araba-ve-sarkaç-newton-ve-lagrange) | Yaylı araba + sarkaç (Lagrangian examples) | Newton, Lagrange, MATLAB animasyonu | [`ornek3_araba_sarkac`](ornek3_araba_sarkac/) |

MATLAB kodları R2025b ile denendi; sembolik türetimler için Symbolic Math Toolbox gerekiyor. İlgili klasöre geçip dosya adını yazmak yeterli:

```matlab
cd ornek3_araba_sarkac
ornek3_animasyon
```

---

## Örnek 3: Yaylı araba ve sarkaç (Newton ve Lagrange)

ME 502 Advanced Dynamics, ders notu *Lagrangian examples* (Dr. S. Kapucu), Örnek 3, slayt 5–11.

![Animasyon karesi](ornek3_araba_sarkac/sekiller/animasyon_karesi.png)

### Problem

Kütlesi $m_1$ olan araba, sabiti $k$ olan yayla duvara bağlı ve sürtünmesiz bir ray üzerinde hareket ediyor. Arabaya yatay $F(t)$ kuvveti etkiyor. Arabanın pimine, uzunluğu $l$ olan kütlesiz bir çubukla $m_2$ kütleli sarkaç asılı. Tekerlek ataleti ihmal ediliyor.

```
   duvar --[ k ]-- [ araba m1 ] --> F(t)      (sürtünmesiz ray)
                         |\
                         | \  l
                         |θ \
                             o m2
```

Sistemin serbestlik derecesi 2. Genelleştirilmiş koordinatlar:

- $x$: arabanın yay serbest konumundan yer değiştirmesi (sağa +)
- $\theta$: sarkacın düşeyle yaptığı açı (sağa +)

Eksenler: $x$ sağa ($\hat\imath$), $y$ yukarı ($\hat\jmath$), $\hat k$ sayfadan dışarı.

### Sonuç (iki yöntem de bunu veriyor)

$$
(m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta + kx = F
$$

$$
l\ddot\theta + \ddot x\cos\theta + g\sin\theta = 0
\qquad\Longleftrightarrow\qquad
m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta + m_2 g l\sin\theta = 0
$$

İkinci denklemin iki yazılışı aynı denklem; sağdaki, soldakinin $m_2 l$ katı.

---

### 1. Lagrange yöntemi

#### 1.1 Konumlar

$$
\vec r_1 = x\,\hat\imath \qquad\text{(araba, pim)}
$$

$$
\vec r_2 = (x + l\sin\theta)\,\hat\imath - l\cos\theta\,\hat\jmath \qquad\text{(sarkaç ucu)}
$$

Pimden $m_2$'ye giden vektör $\vec r_{2/pim} = l\sin\theta\,\hat\imath - l\cos\theta\,\hat\jmath$. Açı düşeyden ölçüldüğü için yatay bileşen $\sin$, düşey bileşen $\cos$ ile yazılıyor. $m_2$ pimin altında olduğu için düşey bileşen eksi.

#### 1.2 Hızlar (zincir kuralı)

$$
\vec v_1 = \dot x\,\hat\imath, \qquad
\vec v_2 = (\dot x + l\dot\theta\cos\theta)\,\hat\imath + l\dot\theta\sin\theta\,\hat\jmath
$$

$$
v_2^2 = \dot x^2 + 2l\dot x\dot\theta\cos\theta + l^2\dot\theta^2(\cos^2\theta + \sin^2\theta)
= \dot x^2 + l^2\dot\theta^2 + 2l\dot x\dot\theta\cos\theta
$$

#### 1.3 Enerjiler ve Lagrangian

$$
T = \tfrac12 m_1\dot x^2 + \tfrac12 m_2 v_2^2
= \tfrac12(m_1+m_2)\dot x^2 + \tfrac12 m_2\left(l^2\dot\theta^2 + 2l\dot x\dot\theta\cos\theta\right)
$$

$$
V = \tfrac12 kx^2 + m_2 g l(1-\cos\theta)
$$

$$
L = T - V
$$

Arabanın yüksekliği değişmediği için $m_1 g$'nin potansiyeli sabittir, $V$'ye yazılmaz.

#### 1.4 Genelleştirilmiş kuvvetler

Yay ve yerçekimi $V$ içinde. Geriye korunumsuz tek kuvvet $F$ kalıyor; araba üzerinde, $\hat\imath$ yönünde:

$$
Q_x = F\,\hat\imath\cdot\frac{\partial\vec r_1}{\partial x} = F, \qquad
Q_\theta = F\,\hat\imath\cdot\frac{\partial\vec r_1}{\partial\theta} = 0
$$

Zemin tepkisi $N$, $\delta\vec r_1 = \delta x\,\hat\imath$'ye dik olduğu için iş yapmaz ve denkleme girmez.

#### 1.5 $x$ denklemi

$$
\frac{\partial L}{\partial\dot x} = (m_1+m_2)\dot x + m_2 l\dot\theta\cos\theta
$$

$$
\frac{d}{dt}\frac{\partial L}{\partial\dot x} = (m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta,
\qquad
\frac{\partial L}{\partial x} = -kx
$$

$$
\frac{d}{dt}\frac{\partial L}{\partial\dot x} - \frac{\partial L}{\partial x} = Q_x
\;\Rightarrow\;
\boxed{(m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta + kx = F}
$$

#### 1.6 $\theta$ denklemi

$$
\frac{\partial L}{\partial\dot\theta} = m_2 l^2\dot\theta + m_2 l\dot x\cos\theta
$$

$$
\frac{d}{dt}\frac{\partial L}{\partial\dot\theta} = m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta - m_2 l\dot x\dot\theta\sin\theta,
\qquad
\frac{\partial L}{\partial\theta} = -m_2 l\dot x\dot\theta\sin\theta - m_2 g l\sin\theta
$$

Çıkarınca $m_2 l\dot x\dot\theta\sin\theta$ terimleri birbirini götürür:

$$
\boxed{m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta + m_2 g l\sin\theta = 0}
$$

---

### 2. Newton yöntemi

#### 2.1 Serbest cisim diyagramları

**Araba ($m_1$):** $F$ sağa, yay $kx$ sola, ağırlık $m_1 g$ aşağı, zemin tepkisi $N$ yukarı. Çubuk arabayı sarkaca doğru çeker:

$$
\vec T_{araba} = T(\sin\theta\,\hat\imath - \cos\theta\,\hat\jmath)
$$

**Sarkaç ucu ($m_2$):** çubuk kuvveti pime doğru, ağırlık aşağı:

$$
\vec T = T(-\sin\theta\,\hat\imath + \cos\theta\,\hat\jmath), \qquad \vec W_2 = -m_2 g\,\hat\jmath
$$

#### 2.2 $m_2$'nin ivmesi (rijit cisim formülü)

Ders notu *Dynamics of Rigid Body Kinematics*, slayt 13:
$\vec a = \vec a_o + \dot{\vec\omega}\times\vec r + \vec\omega\times(\vec\omega\times\vec r)$.

Burada $\vec a_o = \ddot x\,\hat\imath$ (pim), $\vec\omega = \dot\theta\,\hat k$, $\dot{\vec\omega} = \ddot\theta\,\hat k$ ve $\vec r = l\sin\theta\,\hat\imath - l\cos\theta\,\hat\jmath$ (pimden $m_2$'ye).

Teğetsel terim ($\hat k\times\hat\imath = \hat\jmath$, $\hat k\times\hat\jmath = -\hat\imath$):

$$
\dot{\vec\omega}\times\vec r = l\ddot\theta\,(\cos\theta\,\hat\imath + \sin\theta\,\hat\jmath)
$$

Merkezcil terim (pime doğru):

$$
\vec\omega\times\vec r = l\dot\theta\,(\cos\theta\,\hat\imath + \sin\theta\,\hat\jmath), \qquad
\vec\omega\times(\vec\omega\times\vec r) = l\dot\theta^2\,(-\sin\theta\,\hat\imath + \cos\theta\,\hat\jmath)
$$

Toplam:

$$
\vec a_2 = \left(\ddot x + l\ddot\theta\cos\theta - l\dot\theta^2\sin\theta\right)\hat\imath
+ \left(l\ddot\theta\sin\theta + l\dot\theta^2\cos\theta\right)\hat\jmath
$$

Kontrol: $\vec v_2$'nin zamana göre türevi aynı sonucu verir.

#### 2.3 Dört Newton denklemi

| Denklem | Cisim, eksen | Denklem |
|---|---|---|
| A1 | araba, $x$ | $F - kx + T\sin\theta = m_1\ddot x$ |
| A2 | araba, $y$ | $N - m_1 g - T\cos\theta = 0$ |
| B1 | sarkaç, $x$ | $-T\sin\theta = m_2(\ddot x + l\ddot\theta\cos\theta - l\dot\theta^2\sin\theta)$ |
| B2 | sarkaç, $y$ | $T\cos\theta - m_2 g = m_2(l\ddot\theta\sin\theta + l\dot\theta^2\cos\theta)$ |

Bilinmeyenler: $\ddot x$, $\ddot\theta$, $T$, $N$. A2'nin sağ tarafı sıfır, çünkü araba düşey hareket etmiyor; bu denklem sadece $N$'yi verir.

#### 2.4 $x$ denklemi: A1 + B1

$T\sin\theta$ terimleri birbirini götürür (iç kuvvet, etki-tepki):

$$
F - kx = m_1\ddot x + m_2\left(\ddot x + l\ddot\theta\cos\theta - l\dot\theta^2\sin\theta\right)
$$

$$
\boxed{(m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta + kx = F}
$$

#### 2.5 $\theta$ denklemi: B1 $\cdot\cos\theta$ + B2 $\cdot\sin\theta$

Bu işlem, $m_2$'nin denklemini çubuğa dik doğrultuya ($\hat e_\theta = \cos\theta\,\hat\imath + \sin\theta\,\hat\jmath$) izdüşürür. $T$ çubuk boyunca olduğu için düşer:

$$
-T\sin\theta\cos\theta + T\cos\theta\sin\theta - m_2 g\sin\theta
= m_2\left(\ddot x\cos\theta + l\ddot\theta\cos^2\theta - l\dot\theta^2\sin\theta\cos\theta + l\ddot\theta\sin^2\theta + l\dot\theta^2\sin\theta\cos\theta\right)
$$

$\dot\theta^2$ terimleri birbirini götürür ve $\cos^2\theta + \sin^2\theta = 1$ olur:

$$
-m_2 g\sin\theta = m_2\left(\ddot x\cos\theta + l\ddot\theta\right)
$$

$m_2$'ye bölünce:

$$
\boxed{l\ddot\theta + \ddot x\cos\theta + g\sin\theta = 0}
$$

| Terim | Anlamı |
|---|---|
| $l\ddot\theta$ | $m_2$'nin pim etrafındaki teğetsel ivmesi |
| $\ddot x\cos\theta$ | pimin (arabanın) ivmesinin teğetsel bileşeni; $F$'nin etkisi buradan gelir |
| $g\sin\theta$ | yerçekiminin teğetsel bileşeni |

Cosθ ve sinθ ile çarpıp toplamak sonucu değiştirmez. Bu bir eksen döndürmedir; dönüşüm matrisinin determinantı $\cos^2\theta + \sin^2\theta = 1$, yani her $\theta$'da geri alınabilir.

#### 2.6 Newton'un ek olarak verdikleri: $T$ ve $N$

B1 ve B2'yi çubuk doğrultusuna izdüşürünce:

$$
T = m_2\left(g\cos\theta + l\dot\theta^2 - \ddot x\sin\theta\right)
$$

A2 ve B2 birleşince (ya da bütün sistemin $y$ denkleminden):

$$
N - m_1 g - m_2 g = m_2\,a_{2y}
\;\Rightarrow\;
N = (m_1+m_2)g + m_2\left(l\ddot\theta\sin\theta + l\dot\theta^2\cos\theta\right)
$$

Bu denklemde $\ddot x$ yok, çünkü yatay bir ivme $y$ denklemine giremez. Kontrol: sarkaç durgun ve dik aşağıdayken $N = (m_1+m_2)g$.

---

### 3. Karşılaştırma

**$x$ denklemi:**

| Terim | Newton | Lagrange | Oran (L/N) |
|---|---|---|---|
| $\ddot x$ | $m_1+m_2$ | $m_1+m_2$ | 1 |
| $\ddot\theta$ | $m_2 l\cos\theta$ | $m_2 l\cos\theta$ | 1 |
| geri kalan | $kx - F - m_2 l\dot\theta^2\sin\theta$ | $kx - F - m_2 l\dot\theta^2\sin\theta$ | 1 |

**$\theta$ denklemi:**

| Terim | Newton | Lagrange | Oran (L/N) |
|---|---|---|---|
| $\ddot x$ | $\cos\theta$ | $m_2 l\cos\theta$ | $m_2 l$ |
| $\ddot\theta$ | $l$ | $m_2 l^2$ | $m_2 l$ |
| geri kalan | $g\sin\theta$ | $m_2 g l\sin\theta$ | $m_2 l$ |

- $x$ denklemi iki yöntemde birebir aynı.
- $\theta$ denkleminde her terim aynı $m_2 l$ çarpanıyla büyümüş. Newton'da $m_2$'nin teğet doğrultudaki kuvvet dengesi (birim m/s²), Lagrange'da pime göre moment dengesi (birim N·m) yazılıyor.
- Fiziksel olarak iki sonuç aynı; aynı $x(t)$ ve $\theta(t)$ çıkar.

| Konu | Lagrange | Newton |
|---|---|---|
| Ne yazılıyor | $T$ ve $V$ (skaler) | her cisim için $\sum\vec F = m\vec a$ |
| İvme | gerekmiyor, $v_2^2$ yeterli | $\vec a_2$ gerekli |
| Bilinmeyenler | 2 ($\ddot x$, $\ddot\theta$) | 4 ($\ddot x$, $\ddot\theta$, $T$, $N$) |
| İç kuvvetler | görünmez | $T$ ve $N$ bulunur |

---

### 4. Matris biçimi ve slayt 11'deki işaret hatası

$$
\begin{bmatrix} m_1+m_2 & m_2 l\cos\theta \\ m_2 l\cos\theta & m_2 l^2 \end{bmatrix}
\begin{bmatrix}\ddot x\\ \ddot\theta\end{bmatrix}
+
\begin{bmatrix} 0 & -m_2 l\sin\theta \\ 0 & 0\end{bmatrix}
\begin{bmatrix}\dot x^2\\ \dot\theta^2\end{bmatrix}
+
\begin{bmatrix} kx \\ m_2 g l\sin\theta\end{bmatrix}
=
\begin{bmatrix} F \\ 0\end{bmatrix}
$$

> **Not:** Slayt 11'deki matriste ikinci matrisin elemanı $+m_2 l\sin\theta$ yazılmış. Doğrusu $-m_2 l\sin\theta$. Aynı slayttaki skaler denklem doğru.

$$
\det M = m_2 l^2\left(m_1 + m_2\sin^2\theta\right) > 0
$$

---

### 5. MATLAB

[`ornek3_araba_sarkac/ornek3_animasyon.m`](ornek3_araba_sarkac/ornek3_animasyon.m):

1. Lagrange denklemlerini sembolik olarak türetir.
2. Newton denklemlerini sembolik olarak türetir ($m_2$'nin ivmesi rijit cisim formülüyle).
3. İki sonucu terim terim tablo hâlinde karşılaştırır ve eşitliği kontrol eder.
4. Denklemleri `ode45` ile çözer, $T$ ve $N$'yi hesaplar.
5. Sistemi canlandırır (araba, yay, sarkaç, $F$ ve $T$ okları, $x(t)$ ve $\theta(t)$ grafikleri).

```matlab
ornek3_animasyon                      % varsayılan değerler
ornek3_animasyon('F0',0,'th0',60)     % kuvvet yok, 60° bırak
ornek3_animasyon('hiz',0.5)           % yarı hızda oynat
ornek3_animasyon('kaydet',true)       % ornek3_animasyon.avi kaydet
s = ornek3_animasyon('goster',false); % sadece hesapla
```

Varsayılanlar: $m_1 = 2$ kg, $m_2 = 1$ kg, $l = 0.5$ m, $k = 40$ N/m, $F = 5\sin(4t)$ N, $\theta_0 = 25°$.

Videoyu ekranlı MATLAB'da kaydet. `matlab -batch` modunda bazı karelerde çizgiler kesik çıkabiliyor.

[`ornek3_araba_sarkac/ornek3_cozum_sayfasi.html`](ornek3_araba_sarkac/ornek3_cozum_sayfasi.html): aynı çözümün etkileşimli web sayfası (tarayıcıda açılır, simülasyonlu).

### Kaynaklar

- `notes/6_Bölüm 5_1 Lagrangian examples.pdf`, slayt 5–11 (`1_merged.pdf` s. 204–210)
- `notes/4_Bölüm 4_1 Dynamics of Rigid Body Kinematics.pdf`, slayt 13 ve 22 (`1_merged.pdf` s. 102 ve 111)
