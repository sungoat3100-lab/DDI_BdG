! ============================================================================
!  spinor_bdg_main_uv.f90
!
!  ルートA (本番用・u,v直接): omega をそのまま求めるフルBdG計算
!
!  spinor_bdg_main_omega2.f90 (ルートB) と同じモデル系・同じ gd スキャンを、
!  omega^2 ではなく omega そのものを固有値とする 6*n3 次元の複素非対称
!  固有値問題
!
!        M (u;v) = omega (u;v),     M = [[A, B],[-B*, -A*]]
!
!  として解く。ARPACKは複素非対称版 (znaupd/zneupd) を使い、
!  rvec=.true. を固定して固有値と固有ベクトル (u,v) を必ず同時に取得する。
!
!  ---------------------------------------------------------------------
!  【ルートBに対する利点】
!
!   (1) omega^2 の平方根を取る操作が不要
!       omega^2 ~ -1e-6 のような微小な負の値が sqrt を通して
!       omega ~ i*1e-3 に「増幅」されて見える問題が原理的に起きない。
!       純虚数の omega (動的不安定性の成長率) がそのまま出る。
!
!   (2) u と v が別々に、複素のまま得られる
!       ルートBでは f=u+v しか得られず、g = L_+f/omega を経由して
!       分離する必要があった。この手続きは omega->0 で発散し、また
!       apply_Lplus が real(8) を返すため gd>0 で虚部を取りこぼして
!       [uv check] の残差が 1.8e-2 まで悪化していた。ルートAではこの
!       分離手続き自体が存在しない。
!
!   (3) BdGノルム Int(|u|^2-|v|^2) が直接計算できる
!       安定モードでは非ゼロ(準粒子として数えられる)、不安定モードと
!       ゼロモードでは厳密にゼロ、という pseudo-Hermiticity の帰結を
!       そのまま検算できる。
!
!   (4) 符号付きの角運動量量子数 m_J が1本のモードから直接読める
!       ルートBの固有ベクトルは実数なので power(+m)=power(-m) が厳密に
!       成立し、1本には符号付き m を割り当てられなかった。そのため
!       縮退部分空間の中で J_z を対角化する後処理 (ANALYZE_JZ) が
!       必要だった。ルートAでは <L_z+F_z>_u をそのまま測ればよい。
!
!   (5) 逆巻き構造が固有ベクトルそのものに現れる
!       m_J=0 のモードでは m_F=+1 成分が e^{-i phi}、m_F=-1 成分が
!       e^{+i phi} に巻く。ルートBではこれを見るために方位角射影で
!       人工的に再構成していた (OUTPUT_REVWIND) が、ルートAでは
!       u をそのまま書き出すだけでよい。
!
!  ---------------------------------------------------------------------
!  【ルートAの数値的な急所と本版での対策】
!
!   M は破れた連続対称性ごとに厳密なゼロモードを持ち、その点で
!   ジョルダンブロックを作るため、シフトインバートなしの Arnoldi法は
!   極端に収束が悪くなる。旧ルートAはゲージU(1)の1本しかデフレーション
!   していなかったが、本モデル系 (磁化ゼロの polar 状態) では
!   スピン回転 F_x, F_y も破れており、しかも polar 多様体上では
!   スピン密度が恒等的にゼロなので DDI を入れてもこの縮退は解けない。
!   つまり常に3本のゼロモードがある。
!
!   本版では build_null_space が候補4本 (gauge, F_x, F_y, F_z) について
!   ||M z||/(||z|| ||M||) を実測し、数値的にゼロモードであるものだけを
!   正規直交化してデフレーションする。射影後の M' ではジョルダン鎖の
!   相方も普通の固有ベクトルに変わるため、ARPACKにとって健全な問題になる。
!
!  ---------------------------------------------------------------------
!  【メモリ見積り (nx=ny=nz=32)】
!    ND_BDG = 6*n3 = 196608,  complex(8) 1本 = 3.15 MB
!      v_arn(ND_BDG,NCV)  : 3.15 * NCV  MB   (NCV=90 -> 284 MB)
!      z_evec(ND_BDG,NEV) : 3.15 * NEV  MB   (NEV=30 ->  95 MB)
!      workd(3*ND_BDG)    : 9.4 MB
!    合計 ~390 MB。Miyabi の1ノードなら問題ないが、NCV を上げるときは
!    線形にメモリが増えることに注意。
!
!  ビルド方法 (例):
!    ifort -O3 -c spinor_bdg_modules_uv.f90
!    ifort -O3 -o spinor_bdg_uv.exe spinor_bdg_modules_uv.o spinor_bdg_main_uv.f90 \
!          -larpack -mkl -heap-arrays
!
!  ★★★ zneupd の中で SIGSEGV が出る場合 (zdotc の ABI 不整合) ★★★
!
!   症状: znaupd は info=0 で正常終了するのに、そのあとの zneupd で落ちる。
!         バックトレースが
!             libmkl_intel_lp64 ... zdotc
!             libarpack.so.2.1.  ... zneupd_
!         のようになっている。
!
!   原因: zneupd は内部で COMPLEX*16 を「返り値として返す関数」zdotc を
!         呼ぶ。この複素返り値の受け渡し規約が GNU Fortran と Intel Fortran で
!         異なるため、ディストリ配布の libarpack (gfortran ビルド) と
!         libmkl_intel_lp64 の zdotc を組み合わせるとスタックが壊れる。
!         MKL がこのために libmkl_gf_lp64 という別インタフェースを
!         用意しているのが、まさにこの問題である。
!         ルートB (omega^2) は実数版 dnaupd/dneupd で ddot しか使わないため
!         この問題が出ない。ルートAで初めて踏むことになる。
!
!   対策 (いずれか):
!    (a) MKL の GNU Fortran 互換インタフェースを使う  <- 最も手軽
!        本コード自身は複素返り値の BLAS 関数を一切呼ばないので安全:
!          ifort -O3 -heap-arrays -o spinor_bdg_uv.exe \
!            spinor_bdg_modules_uv.o spinor_bdg_main_uv.f90 fourier.o \
!            -larpack \
!            -Wl,--start-group \
!              ${MKLROOT}/lib/intel64/libmkl_gf_lp64.a \
!              ${MKLROOT}/lib/intel64/libmkl_sequential.a \
!              ${MKLROOT}/lib/intel64/libmkl_core.a \
!            -Wl,--end-group -lpthread -lm -ldl
!
!    (b) 参照 BLAS に zdotc を解決させる (MKL より先にリンクする)
!          ifort ... -larpack -lblas -llapack -mkl
!
!    (c) arpack-ng を ifort で自前ビルドする  <- 最も確実
!          FC=ifort ./configure --prefix=$HOME/local && make && make install
!
!   切り分け: 同梱の zneupd_link_test.f90 を「同じリンク行で」ビルドして
!   走らせる。n=400 の小さな複素行列を znaupd/zneupd で解くだけなので
!   1秒で終わる。これが落ちるならリンクの問題で本コードとは無関係。
! ============================================================================
program spinor_bdg_main_uv
    use sbdg_data
    use sbdg_solver
    implicit none

    complex(8), allocatable :: Psi(:,:,:,:)
    real(8) :: dV, gd_scan_max, dgd
    integer :: i,j,k

    ! ---- ARPACK の設定 ----
    !  ★NEV/NCV はメモリを線形に食う。32^3 では complex(8) 1本 = 3.15 MB なので
    !      v_arn(ND_BDG,NCV)   = 3.15 * NCV  MB
    !      z_evec(ND_BDG,NEV+1)= 3.15 *(NEV+1) MB
    !    NEV=30, NCV=90 だと合計 450 MB になり、しかも z_evec は zneupd が
    !    初めて書き込むまで実際のページが確保されない (Linux のオーバー
    !    コミット)。そのため「znaupd は完走したのに zneupd に入った瞬間に
    !    落ちる」という症状が出やすい。実績のある安全側の値にしてある。
    integer, parameter :: NEV    = 40
    integer, parameter :: NCV    = 160                  ! NCV > NEV+1, 目安 3*NEV
    integer, parameter :: LWORKL = 3*NCV**2 + 5*NCV    ! 複素非対称 znaupd の公式
    integer, parameter :: N_GD_SCAN = 1

    ! ---- ARPACK のターゲット ----
    !  ★既定は 'LI'。理由:
    !   'SM' は M のスペクトル幅 (32^3, L=16 では運動エネルギーで ~|60|) に対して
    !   欲しい固有値が |omega| ~ 0-2 と内部寄りなので、Arnoldi の収束が非常に
    !   悪い。実測で 32^3 / NEV=30 のとき 32844 回の行列ベクトル積を要した。
    !   一方 'LI' は Im(omega) というスペクトルの「端」を狙うので、
    !   不安定モード (omega = +-i*gamma) は孤立した極値として速く収束する。
    !   本コードの物理的な目的 (動的不安定性の閾値 gd_c、Im(omega) の
    !   スケーリング、不安定モードの m_J と逆巻き構造) は全て 'LI' で足りる。
    !
    !  'SM' : |omega| 最小から。低励起の実スペクトルまで含めて全部欲しい
    !         ときに使う。ただし上記の理由で非常に高コストなので、
    !         gd を1点に絞って (N_GD_SCAN=1) 使うこと。低励起の実モードだけ
    !         なら omega^2 版 (ルートB) の方が桁違いに速い。
    !  ★TOL と WHICH は parameter ではなく「変数」で持つ。
    !    znaupd は tol <= 0 のとき tol に dlamch('EpsMach') を代入する、
    !    つまり TOL は実質 INPUT/OUTPUT 引数である。名前付き定数を渡すと
    !    ifort では読み取り専用セクションに置かれることがあり、書き込みで
    !    実行時エラーになりうる。
    character(len=2) :: ARPACK_WHICH = 'SM'
    real(8)          :: ARPACK_TOL   = 1.0d-8
    integer, parameter :: ARPACK_MAXITR = 20000

    !  gd スキャンで前の点の固有ベクトルを初期ベクトルに使う (branch tracking)
    logical, parameter :: WARM_START = .true.

    !  ★基底状態を gd ループの外で1回だけ求めるか (既定 .true.)
    !
    !  本モデル系の基底状態は psi0 = (0, f, 0) で磁化ゼロなので、スピン密度が
    !  恒等的に S_i = 0 になる。したがって calc_dipole_field_gs は常に 0 を返し、
    !  step_V は gd_val に一切依存しない。さらに mF=+-1 を厳密にゼロで
    !  初期化しているので虚時間発展中も 0 のまま (自己無撞着な固定点)。
    !  つまり psi0 と mu は gd によらず完全に同一であり、36点スキャンで
    !  同じ虚時間発展を36回繰り返すのは純粋な無駄である
    !  (MAXN_GS=2e6 なのでここが計算時間の大半を占めていた可能性が高い)。
    !
    !  ★注意: 磁化した基底状態や渦入りの基底状態に変更した場合、psi0 は
    !  gd に依存するようになるので必ず .false. に戻すこと。
    logical, parameter :: GS_ONCE = .true.

    !  ゼロモードを射影で除去するか。
    !  ★既定は .false.。射影はゼロモード z 自身しか落とせず、ジョルダン鎖の
    !    相方が「生の M の固有ベクトルではない」偽の零固有ベクトルとして残る
    !    ため、かえって NEV を無駄遣いし収束も悪化する
    !    (8^3 の検証で 2265 -> 7104 回、NEV=10 中 6 本が残差 O(1) の偽モード)。
    !    射影しなければ omega ~ 0 のモードは残差 1e-14 の正しい固有ベクトルと
    !    して返るので、BdGノルム ~ 0 と ng_w ~ 1 で識別すれば実害はない。
    !    そのため build_null_space は「除去用」ではなく「同定用」に使う。
    logical, parameter :: USE_DEFLATION = .false.

    complex(8), allocatable :: v_arn(:,:), workd(:), workl(:), resid(:), workev(:)
    complex(8), allocatable :: d_ev(:), z_evec(:,:)
    real(8),    allocatable :: rwork(:)
    logical,    allocatable :: sel(:)

    complex(8), allocatable :: vec(:), Mvec(:), resid_save(:)
    complex(8) :: uu(nx,ny,nz,ncomp), vv(nx,ny,nz,ncomp)
    complex(8) :: sigma, om, cval
    logical :: rvec, have_resid, gs_done

    ! ---- モードごとの診断量 ----
    real(8), allocatable :: tz_n(:), tot_n(:), q_u(:), sd_u(:), q_v(:), sd_v(:)
    real(8), allocatable :: res_rel(:), ng_w(:)
    integer, allocatable :: mL_all(:,:), mLv_all(:,:), phs(:), srt(:), rnk(:)
    !  cnj(k)   : モード k の「複素共役の相手」(固有値 conjg(omega_k)) の番号
    !  cnorm(k) : その相手との交差 tau_z ノルム |C| (KU Eq.341,343)
    integer, allocatable :: cnj(:)
    real(8), allocatable :: cnorm(:)
    real(8), allocatable :: wgt_all(:,:)
    logical, allocatable :: zeronorm(:)

    integer :: mL(ncomp)
    real(8) :: wgt(ncomp)
    real(8) :: tz, tot, rn, dmin, dd
    integer :: ido, info, ierr, iparam(11), ipntr(14), ic, kk, kk2, igd, nconv
    integer :: jbest, aa
    logical :: is_zn, success

    real(8), parameter :: DT_IMAG = 0.001d0
    integer, parameter :: MAXN_GS = 2000000
    real(8), parameter :: EPS_GS  = 1.0d-9

    ! ---- 検証の設定 ----
    logical, parameter :: DO_CHECKS       = .true.
    logical, parameter :: VERBOSE_WINDING = .true.
    real(8), parameter :: IM_VERBOSE_THRESHOLD = 5.0d-3

    ! ---- 固有ベクトル (u,v) のバイナリ保存 ----
    !  1モードあたり ND_BDG*16 = 3.15 MB。全モード×全gd点だと巨大に
    !  なるので、並べ替え後の上位 N_SAVE_MODES 本だけ保存する。
    logical, parameter :: SAVE_EIGVEC   = .true.
    integer, parameter :: N_SAVE_MODES  = 6

    ! ---- 逆巻き構造の出力 (u をそのまま書き出すだけ) ----
    logical, parameter :: OUTPUT_REVWIND = .true.

    !  縮退とみなす |omega| の相対許容誤差。立方格子は連続回転対称性を破るので
    !  本来 1 つの多重項が ~1e-5 程度に微小分裂する。これを跨いでグループ化
    !  しないと縮退度が正しく数えられないため、やや緩めに取る。
    real(8), parameter :: DEGEN_TOL = 1.0d-4

    character(len=64) :: fname

    dV = (L/nx)*(L/ny)*(L/nz)
    gd_scan_max = 60.0d0
    ! N_GD_SCAN=1 (単点計算) でゼロ除算しないようにガードする
    if (N_GD_SCAN > 1) then
        dgd = gd_scan_max / real(N_GD_SCAN-1, 8)
    else
        dgd = 0.0d0
    end if

    print *, "============================================================"
    print *, " Spin-1 dipolar BEC (model system): full BdG (Route A, u&v)"
    print *, " omega を直接対角化 / znaupd-zneupd / ゼロモードのデフレーション付き"
    print *, "============================================================"

    call sbdg_init()
    deflate_null = USE_DEFLATION

    allocate(Psi(nx,ny,nz,ncomp))
    allocate(v_arn(ND_BDG,NCV))
    allocate(workd(3*ND_BDG))
    allocate(workl(LWORKL))
    allocate(resid(ND_BDG))
    allocate(workev(2*NCV))
    allocate(rwork(NCV))
    allocate(sel(NCV))
    allocate(d_ev(NEV+1))
    allocate(z_evec(ND_BDG,NEV+1))
    allocate(vec(ND_BDG), Mvec(ND_BDG), resid_save(ND_BDG))

    allocate(tz_n(NEV), tot_n(NEV), q_u(NEV), sd_u(NEV), q_v(NEV), sd_v(NEV))
    allocate(res_rel(NEV), ng_w(NEV))
    allocate(mL_all(ncomp,NEV), mLv_all(ncomp,NEV), wgt_all(ncomp,NEV))
    allocate(phs(NEV), srt(NEV), rnk(NEV), zeronorm(NEV))
    allocate(cnj(NEV), cnorm(NEV))

    have_resid = .false.
    gs_done    = .false.

    ! ---- メモリ見積りを表示 (落ちたときの切り分け用) ----
    print '(A,I10)',    " ND_BDG                 = ", ND_BDG
    print '(A,F10.1,A)'," v_arn(ND_BDG,NCV)      = ", real(ND_BDG,8)*NCV*16.0d0/1.0d6, " MB"
    print '(A,F10.1,A)'," z_evec(ND_BDG,NEV+1)   = ", real(ND_BDG,8)*(NEV+1)*16.0d0/1.0d6, " MB"
    print '(A,F10.1,A)'," workd(3*ND_BDG)        = ", real(ND_BDG,8)*3*16.0d0/1.0d6, " MB"
    print '(A,F10.1,A)'," 上記の合計             = ", &
        real(ND_BDG,8)*(NCV + NEV + 1 + 3)*16.0d0/1.0d6, " MB"
    print '(A,A2,A,I0,A,I0)', " ARPACK: which=", ARPACK_WHICH, "  NEV=", NEV, "  NCV=", NCV
    flush(6)

    open(30, file="spinor_bdg_scan_uv_gd=0.txt", status='replace')
    write(30,'(A)') "# Route A (full BdG, u&v direct) : gd scan"
    write(30,'(A,2ES23.14)') "# c0 c2 = ", c0_val, c2_val
    write(30,'(A)') "# columns: gd  Bfield  mu  nconv  n_null"
    write(30,'(A)') "#   then per mode: Re(omega) Im(omega) tz_norm q_u sd_u q_v ng_w"// &
                    " u_mL(+1,0,-1) v_mL(+1,0,-1) w(+1) w(0) w(-1) resid phs zeroN"
    write(30,'(A)') "#   ★1つの固有値 omega_n に対応する固有ベクトルは1本で、"// &
                    "その中に 3 つのスピン成分 (u_{+1},u_0,u_{-1}) と (v_{+1},v_0,v_{-1}) が入る。"
    write(30,'(A)') "#   u_mL / v_mL は「同一モードの 3 成分それぞれの方位角巻き数」であって"// &
                    "3 つのモードではない。"
    write(30,'(A)') "#   tz_norm = Int(|u|^2-|v|^2)dV  (安定:+-1 / 不安定・ゼロモード:0)"
    write(30,'(A)') "#   q_u = <L_z+F_z>_u,  q_v = -<L_z-F_z>_v   (両者が一致すれば m_J 確定)"
    write(30,'(A)') "#   mL(a) = 成分aの符号付き方位角巻き数。m_J 確定なら mL = q - m_F(a)"
    write(30,'(A)') "#   ng_w = 対称性由来のゼロモード部分空間との重なり。"// &
                    "tz_norm~0 かつ ng_w~1 なら南部-Goldstoneセクター"
    write(30,'(A)') "#   resid = ||M z - omega z||/||z|| (生の M に対する残差)。"// &
                    "1e-10 程度を超えるモードは信用しないこと"
    write(30,'(A,I0)') "# NEV=", NEV
    flush(30)

    !  ★途中で killed されても跡が残るよう、段階ごとに追記して flush する
    !    進捗ファイル。落ちたときにどの gd のどの段階かがここで分かる。
    open(31, file="progress_uv.txt", status='replace')
    write(31,'(A)') "# stage log : gd  stage  value"
    flush(31)

    do igd = 0, N_GD_SCAN-1
        gd_val = 0.0d0

        print '(A,F8.3)', " --- gd_val = ", gd_val
        flush(6)

        ! ---- 初期状態: 磁化ゼロの polar 状態 (渦なし、実数) ----
        !  mF=+-1 は厳密にゼロで種を撒く。polar状態が動的に不安定でも
        !  自己無撞着な固定点なので、虚時間発展はそこに留まる。
        !  BdGはその状態の周りの線形安定性を別途正しく調べる。
        if ((.not. GS_ONCE) .or. (.not. gs_done)) then
            Psi = cmplx(0.0d0,0.0d0,8)
            do k=1,nz; do j=1,ny; do i=1,nx
                Psi(i,j,k,2) = cmplx(exp(-0.5d0*(xg(i)**2+yg(j)**2+zg(k)**2)), 0.0d0, 8)
                Psi(i,j,k,1) = cmplx(0.0d0, 0.0d0, 8)
                Psi(i,j,k,3) = cmplx(0.0d0, 0.0d0, 8)
            end do; end do; end do
            call normalize(Psi)

            print *, "  [1] Ground state search (imaginary time)"
            call ground_state(Psi, DT_IMAG, MAXN_GS, EPS_GS, mu_chem)
            print '(A,F12.6)', "     mu = ", mu_chem
            psi0    = Psi
            gs_done = .true.
        else
            print '(A,F12.6)', "  [1] Ground state: 前の gd 点の結果を再利用 (gd 非依存)  mu = ", mu_chem
        end if

        !  Beff_gs / Fpsi0 / n0_dens 自体は gd に依存しないが、
        !  build_null_space は apply_BdG_operator_raw を使うので gd 依存。
        !  安いので毎回呼ぶ。
        call precompute_gs_fields()
        write(31,'(F10.4,A,I4,A,ES14.6)') gd_val, "  nullspace n_null=", n_null, &
            "  gauge_resid=", max(null_resid(1),0.0d0)
        flush(31)
        flush(6)

        if (DO_CHECKS) then

            ! ---- 検証: L_- psi0 (= (A-B)psi0) は厳密にゼロのはず ----
            block
                real(8) :: psi0_re(nx,ny,nz,ncomp), Lm_out(nx,ny,nz,ncomp), gtest_norm
                do aa=1,ncomp
                    psi0_re(:,:,:,aa) = real(psi0(:,:,:,aa), kind=8)
                end do
                call apply_Lminus(psi0_re, Lm_out)
                gtest_norm = sqrt(sum(Lm_out**2))
                print '(A,ES12.4)', "     |L_- psi0| (should be ~0) = ", gtest_norm
            end block

            ! ============================================================
            !  A のエルミート性と B の転置対称性
            !
            !  pseudo-Hermiticity  M^dagger = tau_z M tau_z  が成立するには
            !    A = A^dagger,  B = B^T
            !  が必要。ルートAでは A,B が実数である必要は一切ないので、
            !  ここが機械精度で立っていればルートAの前提は満たされている。
            !  (ルートBはさらに A,B が実であることを要求していた)
            ! ============================================================
            block
                complex(8), allocatable :: chi1(:,:,:,:), chi2(:,:,:,:)
                complex(8), allocatable :: Achi1(:,:,:,:), Achi2(:,:,:,:)
                complex(8), allocatable :: Bchi1(:,:,:,:), Bchi2(:,:,:,:)
                real(8),    allocatable :: r1(:,:,:,:), r2(:,:,:,:)
                real(8),    allocatable :: i1(:,:,:,:), i2(:,:,:,:)
                complex(8) :: ip_A_12, ip_A_21, ip_B_12, ip_B_21
                real(8) :: herm_err, symm_err, scale_A, scale_B
                integer :: seed_size
                integer, allocatable :: seed_arr(:)

                allocate(chi1(nx,ny,nz,ncomp), chi2(nx,ny,nz,ncomp))
                allocate(Achi1(nx,ny,nz,ncomp), Achi2(nx,ny,nz,ncomp))
                allocate(Bchi1(nx,ny,nz,ncomp), Bchi2(nx,ny,nz,ncomp))
                allocate(r1(nx,ny,nz,ncomp), r2(nx,ny,nz,ncomp))
                allocate(i1(nx,ny,nz,ncomp), i2(nx,ny,nz,ncomp))
                call random_seed(size=seed_size)
                allocate(seed_arr(seed_size))
                seed_arr = 20260719
                call random_seed(put=seed_arr)
                call random_number(r1); call random_number(i1)
                call random_number(r2); call random_number(i2)
                deallocate(seed_arr)
                ! ★ルートAでは複素テストベクトルで検査する
                chi1 = cmplx(r1-0.5d0, i1-0.5d0, 8)
                chi2 = cmplx(r2-0.5d0, i2-0.5d0, 8)

                call apply_A(chi1, Achi1)
                call apply_A(chi2, Achi2)
                call apply_B(chi1, Bchi1)
                call apply_B(chi2, Bchi2)

                ip_A_12 = sum(conjg(chi1)*Achi2)
                ip_A_21 = sum(conjg(Achi1)*chi2)
                scale_A = max(abs(ip_A_12), abs(ip_A_21), 1.0d-300)
                herm_err = abs(ip_A_12 - ip_A_21) / scale_A

                ! 複素対称性 B = B^T は  chi1^T B chi2 = chi2^T B chi1  で測る
                ! (共役を取らないことに注意。B はエルミートではなく複素対称)
                ip_B_12 = sum(chi1*Bchi2)
                ip_B_21 = sum(chi2*Bchi1)
                scale_B = max(abs(ip_B_12), abs(ip_B_21), 1.0d-300)
                symm_err = abs(ip_B_12 - ip_B_21) / scale_B

                print '(A,ES12.4)', "     [A hermiticity]  |<c1,Ac2>-<Ac1,c2>| / scale = ", herm_err
                print '(A,ES12.4)', "     [B symmetry   ]  |c1^T B c2 - c2^T B c1| / scale = ", symm_err
                deallocate(chi1, chi2, Achi1, Achi2, Bchi1, Bchi2, r1, r2, i1, i2)
            end block

            ! ============================================================
            !  particle-hole対称性を演算子の恒等式として検証
            !     C = tau_x K  に対して  M(Cw) = -C(Mw)
            !  固有ベクトルを一切使わずランダムベクトル1本で確認できる。
            !  これは M が [[A,B],[-B*,-A*]] の構造を実装しているかの検査。
            ! ============================================================
            block
                ! ★ND_BDG 次元を自動配列(スタック)で取ると 32^3 では
                !   3.15MB x 7 = 22MB になり既定のスタックを溢れさせる。
                !   必ず allocatable (ヒープ) にする。
                complex(8), allocatable :: w(:), Hw(:), Cw(:), lhs(:), rhs(:)
                real(8),    allocatable :: wr(:), wi(:)
                real(8) :: phs_resid, phs_scale
                integer :: off_u, off_v, sd_size2
                integer, allocatable :: sd2(:)

                call random_seed(size=sd_size2)
                allocate(sd2(sd_size2)); sd2 = 20260721
                call random_seed(put=sd2); deallocate(sd2)
                allocate(w(ND_BDG), Hw(ND_BDG), Cw(ND_BDG), lhs(ND_BDG), rhs(ND_BDG))
                allocate(wr(ND_BDG), wi(ND_BDG))
                call random_number(wr); call random_number(wi)
                w = cmplx(wr-0.5d0, wi-0.5d0, 8)

                call apply_BdG_operator_raw(w, Hw)

                do aa=1,ncomp
                    off_u = (aa-1)*n3
                    off_v = (ncomp+aa-1)*n3
                    Cw(off_u+1:off_u+n3) = conjg(w(off_v+1:off_v+n3))
                    Cw(off_v+1:off_v+n3) = conjg(w(off_u+1:off_u+n3))
                end do

                call apply_BdG_operator_raw(Cw, lhs)

                do aa=1,ncomp
                    off_u = (aa-1)*n3
                    off_v = (ncomp+aa-1)*n3
                    rhs(off_u+1:off_u+n3) = -conjg(Hw(off_v+1:off_v+n3))
                    rhs(off_v+1:off_v+n3) = -conjg(Hw(off_u+1:off_u+n3))
                end do

                phs_resid = sqrt(sum(abs(lhs - rhs)**2))
                phs_scale = max(sqrt(sum(abs(lhs)**2)), 1.0d-300)
                print '(A,ES12.4)', "     [PHS operator ]  ||M(Cw) + C(Mw)|| / ||M(Cw)|| = ", &
                    phs_resid/phs_scale
                deallocate(w, Hw, Cw, lhs, rhs, wr, wi)
            end block

        end if

        print *, "  [2] Full BdG spectrum via ARPACK (znaupd/zneupd)"

        ! ---- ARPACK 逆通信ループ ----
        ido = 0; iparam = 0
        iparam(1) = 1; iparam(3) = ARPACK_MAXITR; iparam(7) = 1

        if (WARM_START .and. have_resid) then
            resid = resid_save
            if (USE_DEFLATION) call project_out_null(resid)
            info = 1
        else
            resid = cmplx(0.0d0,0.0d0,8)
            info = 0
        end if

        ic = 0
        do
            call znaupd(ido, 'I', ND_BDG, ARPACK_WHICH, NEV, ARPACK_TOL, resid, NCV, &
                        v_arn, ND_BDG, iparam, ipntr, workd, workl, LWORKL, rwork, info)
            if (ido==1 .or. ido==-1) then
                ic = ic + 1
                call apply_BdG_operator(workd(ipntr(1):ipntr(1)+ND_BDG-1), &
                                        workd(ipntr(2):ipntr(2)+ND_BDG-1))
                if (mod(ic,200) == 0) print '(A,I8)', "     ... znaupd matvec count = ", ic
            else
                exit
            end if
        end do
        print '(A,I8,A,I4)', "     ARPACK matvec=", ic, "  info=", info
        flush(6)
        write(31,'(F10.4,A,I10,A,I4)') gd_val, "  znaupd done matvec=", ic, "  info=", info
        flush(31)

        success = (info==0 .or. info==1)
        if (.not. success) then
            print '(A,I4)', "     ARPACK FAILED info=", info
            write(30,'(3ES23.14,2I6)', advance='no') gd_val, Bfield, mu_chem, 0, n_null
            write(30,*)
            flush(30)
            cycle
        end if

        ! ---- 固有値と固有ベクトルを必ず同時に取得 (rvec=.true. 固定) ----
        !  ★ここで z_evec(ND_BDG,NEV+1) に初めて書き込みが起きる。Linux は
        !    メモリをオーバーコミットするので、allocate が通っていても
        !    実際のページ確保はこの瞬間まで遅延される。メモリが足りない場合
        !    「znaupd は完走したのに zneupd で落ちる」という形で現れるので、
        !    このメッセージが出た直後に死んだらメモリ不足を疑うこと。
        print '(A,F8.1,A)', "     calling zneupd ... (z_evec touch = ", &
            real(ND_BDG,8)*(NEV+1)*16.0d0/1.0d6, " MB)"
        flush(6)
        rvec = .true.
        sigma = cmplx(0.0d0,0.0d0,8)
        sel = .true.
        call zneupd(rvec, 'A', sel, d_ev, z_evec, ND_BDG, sigma, workev, &
                    'I', ND_BDG, ARPACK_WHICH, NEV, ARPACK_TOL, resid, NCV, &
                    v_arn, ND_BDG, iparam, ipntr, workd, workl, LWORKL, rwork, ierr)
        if (ierr/=0) print '(A,I4)', "     zneupd info=", ierr

        nconv = iparam(5)
        print '(A,I5)', "     converged Ritz values = ", nconv
        flush(6)
        write(31,'(F10.4,A,I6,A,I4)') gd_val, "  zneupd done nconv=", nconv, "  ierr=", ierr
        flush(31)
        if (nconv <= 0) then
            write(30,'(3ES23.14,2I6)', advance='no') gd_val, Bfield, mu_chem, 0, n_null
            write(30,*)
            flush(30)
            cycle
        end if

        if (WARM_START) then
            resid_save = z_evec(:,1)
            have_resid = .true.
        end if

        ! ================================================================
        !  [3] モードごとの後処理
        ! ================================================================
        do kk = 1, nconv
            vec = z_evec(:,kk)
            call unpack_uv(vec, uu, vv)
            call normalize_bdg_mode(uu, vv, is_zn)
            call pack_uv(uu, vv, vec)
            z_evec(:,kk) = vec
            zeronorm(kk) = is_zn

            ! ---- 残差は「生の」演算子に対して測る (デフレーション前) ----
            call apply_BdG_operator_raw(vec, Mvec)
            rn = sqrt(sum(abs(vec)**2))
            res_rel(kk) = sqrt(sum(abs(Mvec - d_ev(kk)*vec)**2)) / max(rn,1.0d-300)

            call bdg_norm_uv(uu, vv, tz_n(kk), tot_n(kk))
            call mode_qz(uu, .true.,  q_u(kk), sd_u(kk))
            call mode_qz(vv, .false., q_v(kk), sd_v(kk))
            call winding_spectrum(uu, mL, wgt, &
                 verbose=(VERBOSE_WINDING .and. abs(aimag(d_ev(kk))) > IM_VERBOSE_THRESHOLD))
            mL_all(:,kk)  = mL
            ! ★重みは u,v 合わせた全体に対する各スピン成分の比にする
            !   (u だけの比だと v に偏ったモードで誤解を招く)
            do aa = 1, ncomp
                wgt_all(aa,kk) = ( sum(abs(uu(:,:,:,aa))**2) &
                                 + sum(abs(vv(:,:,:,aa))**2) )*dV
            end do
            wgt_all(:,kk) = wgt_all(:,kk)/max(sum(wgt_all(:,kk)), 1.0d-300)
            ! ★v 側の巻き数も出す。m_J が確定していれば u と一致するはず。
            call winding_spectrum(vv, mL, wgt)
            mLv_all(:,kk) = mL

            ! ---- ゼロモード部分空間との重なり ----
            ng_w(kk) = 0.0d0
            if (null_ready) then
                do kk2 = 1, n_null
                    dd = abs(sum(conjg(nullvec(:,kk2))*vec))/max(rn,1.0d-300)
                    ng_w(kk) = ng_w(kk) + dd*dd
                end do
                ng_w(kk) = sqrt(min(1.0d0, ng_w(kk)))
            end if
        end do

        ! ================================================================
        !  particle-hole の相手を探す:  omega  <->  -conjg(omega)
        !
        !  BdG の一般論として、(u,v) が固有値 omega の固有ベクトルなら
        !  (v*,u*) は固有値 -conjg(omega) の固有ベクトルになる。
        !  ここでは「-conjg(omega_kk) に最も近い固有値」を総当たりで探し、
        !  その番号を phs(kk) に入れる。
        ! ================================================================
        do kk = 1, nconv
            dmin = huge(1.0d0); jbest = kk
            do kk2 = 1, nconv
                dd = abs(d_ev(kk2) + conjg(d_ev(kk)))   ! |omega_kk2 + conjg(omega_kk)|
                if (dd < dmin) then; dmin = dd; jbest = kk2; end if
            end do
            phs(kk) = jbest
        end do

        ! ================================================================
        !  複素共役の相手を探し、交差 tau_z ノルムを計算する
        !    (Kawaguchi-Ueda Phys.Rep.520 Sec.5.5, Eqs.(340)-(343))
        !
        !  動的不安定モードは固有値が複素になるため、自分自身との
        !  tau_z ノルム u^dag u - v^dag v が厳密にゼロになり (Eq.340)、
        !  そのままでは準粒子として規格化できない。
        !  KU は複素共役の対 (E_a, E_b = conjg(E_a)) の「相手との」
        !  交差ノルム (Eq.341,343) を規格化条件に使うことで解決している。
        !
        !  ここでやること:
        !    1. conjg(omega_kk) に最も近い固有値を持つモードを探す -> cnj(kk)
        !    2. その相手との交差ノルム |C| を計算する            -> cnorm(kk)
        !
        !  読み方:
        !    実固有値のモード  : 相手は自分自身。|C| は通常の tau_z ノルム
        !                        と同じ 1 になる。
        !    複素固有値のモード: 自分との tau_z ノルムは 0 だが、|C| は
        !                        非ゼロになるはず。これが非ゼロなら
        !                        Eq.(344),(345) の組み替えで準粒子を定義できる。
        !                        ゼロなら対の相手が計算されていない
        !                        (NEV 不足など) 可能性がある。
        ! ================================================================
        do kk = 1, nconv
            dmin = huge(1.0d0); jbest = kk
            do kk2 = 1, nconv
                dd = abs(d_ev(kk2) - conjg(d_ev(kk)))   ! |omega_kk2 - conjg(omega_kk)|
                if (dd < dmin) then; dmin = dd; jbest = kk2; end if
            end do
            cnj(kk) = jbest
            call cross_tz_norm(z_evec(:,kk), z_evec(:,jbest), cval)
            cnorm(kk) = abs(cval)
        end do

        ! ---- 並べ替え: Im(omega) 降順 -> |omega| 昇順 ----
        do kk = 1, nconv; srt(kk) = kk; end do
        do kk = 1, nconv-1
            do kk2 = 1, nconv-kk
                i = srt(kk2); j = srt(kk2+1)
                if ( aimag(d_ev(i)) < aimag(d_ev(j)) - 1.0d-12 .or.       &
                   ( abs(aimag(d_ev(i))-aimag(d_ev(j))) <= 1.0d-12 .and.  &
                     abs(d_ev(i)) > abs(d_ev(j)) ) ) then
                    srt(kk2) = j; srt(kk2+1) = i
                end if
            end do
        end do
        do kk = 1, nconv; rnk(srt(kk)) = kk; end do

        ! ---- 画面出力 ----
        ! ==============================================================
        !  ★出力は「固有値ごとのブロック」にする。
        !
        !  1 つの固有値 omega_n に対応する固有ベクトルは 1 本であり、
        !  その中に 3 つのスピン成分が入っている:
        !        z_n = ( u_{+1,n}, u_{0,n}, u_{-1,n},
        !                v_{+1,n}, v_{0,n}, v_{-1,n} )
        !  したがって m_L は「3 つのモード」ではなく「1 つのモードの
        !  3 成分」である。表を横に並べると誤読されるので、omega を
        !  見出しにして u と v をぶら下げる形で出す。
        ! ==============================================================
        print '(A)', "  ------------------------------------------------------"// &
                     "----------------------------"
        do kk = 1, nconv
            j  = srt(kk)
            om = d_ev(j)
            print '(A)', ""
            print '(A,I3,A,ES16.8,SP,ES16.8,A)', "  [mode ", kk, "]  omega = ", &
                real(om), aimag(om), " i"
            print '(A,F9.4,A,F9.4,A,F8.4,A,F8.4,A,ES10.2,A,I3,A,L2)',                 &
                "     tau_z norm =", tz_n(j), "    q_u =", q_u(j),                    &
                " (sd", sd_u(j), ")   q_v =", q_v(j),                                 &
                "   resid =", res_rel(j), "   PH partner =", rnk(phs(j)),             &
                "   zeroN =", zeronorm(j)
            print '(A,F7.4)', "     NG overlap =", ng_w(j)
            !  KU Eq.(341),(343) の交差 tau_z ノルム。
            !  複素固有値のモードは自分との tau_z ノルムがゼロなので、
            !  複素共役の相手との交差ノルムで準粒子を規格化する。
            print '(A,I3,A,F10.5)', "     conj. partner =", rnk(cnj(j)), &
                "   cross tau_z norm |C| =", cnorm(j)

            ! ==========================================================
            !  固有ベクトルの 6 成分をそのまま並べて表示する。
            !
            !     z_n = ( u_{+1}, u_0, u_{-1}, v_{+1}, v_0, v_{-1} )
            !
            !  各成分について
            !    norm  = Int |.|^2 dV        成分の重み (u,v 合計で 1 に規格化)
            !    max   = max |.|             最大振幅
            !    m_L   = 符号付き方位角巻き数
            !    m_J   = m_L + m_F (u側) / -m_L + m_F (v側)
            !            H-K PRA 84, 043638 Eqs.(5),(6) より u と v で
            !            Sz の符号が逆になるため作り方が違う。
            !  m_J が 6 成分すべてで揃っていれば、そのモードは m_J の
            !  固有状態 (sd_u が小さいことと対応)。
            ! ==========================================================
            print '(A)', "     eigenvector components (1 eigenvalue -> 6 fields):"
            print '(A)', "        field      norm        max|.|      m_L    m_J"
            call unpack_uv(z_evec(:,j), uu, vv)
            do aa = 1, ncomp
                print '(A,I2,A,F12.6,ES13.4,I7,I7)',                          &
                    "        u_{", 2-aa, "}  ", sum(abs(uu(:,:,:,aa))**2)*dV, &
                    maxval(abs(uu(:,:,:,aa))), mL_all(aa,j),                  &
                    mL_all(aa,j)+(2-aa)
            end do
            do aa = 1, ncomp
                print '(A,I2,A,F12.6,ES13.4,I7,I7)',                          &
                    "        v_{", 2-aa, "}  ", sum(abs(vv(:,:,:,aa))**2)*dV, &
                    maxval(abs(vv(:,:,:,aa))), mLv_all(aa,j),                 &
                    -mLv_all(aa,j)+(2-aa)
            end do
        end do
        print '(A)', ""
        print '(A)', "  (m_J 列が 3 成分で揃っていればそのモードは m_J の固有状態。"// &
                     " sd_u が小さいことと対応する)"

        ! ==============================================================
        !  ★縮退度の数え上げ
        !
        !  ルートAのスペクトルには +omega と -omega が「別々の固有値として」
        !  両方入る。これは particle-hole 対称性の帰結であって縮退ではない
        !  ので、そのまま数えると縮退度が 2 倍に水増しされる。
        !  (ルートB は固有値が omega^2 で、+omega と -omega が同じ omega^2 に
        !   なるため水増しは起きない。両ルートで数え方が違うことに注意)
        !
        !  物理的なモード数の数え方:
        !    安定モード   : tau_z ノルムが正のものだけ数える (負は PHS 相手)
        !    不安定モード : Im(omega) > 0 のものだけ数える (-i*gamma は相手)
        !    ゼロモード   : ジョルダン対なので 2 本で破れた対称性 1 個
        ! ==============================================================
        block
            integer :: g0, g1, nphys, nraw, ig2
            real(8) :: aref
            logical :: done(NEV)
            done = .false.
            print '(A)', ""
            print '(A)', "  === 縮退度の数え上げ (PHS 相手を除いた物理モード数) ==="
            print '(A)', "     |omega|        raw   physical   type"
            do g0 = 1, nconv
                if (done(srt(g0))) cycle
                aref = abs(d_ev(srt(g0)))
                nraw = 0; nphys = 0
                do g1 = 1, nconv
                    ig2 = srt(g1)
                    if (done(ig2)) cycle
                    if (abs(abs(d_ev(ig2)) - aref) > &
                        DEGEN_TOL*max(aref, 1.0d-8)) cycle
                    done(ig2) = .true.
                    nraw = nraw + 1
                    if (ng_w(ig2) > 0.5d0) then
                        continue                         ! ゼロモードは下で処理
                    else if (aimag(d_ev(ig2)) > 1.0d-6) then
                        nphys = nphys + 1                ! 不安定: Im>0 のみ
                    else if (tz_n(ig2) > 0.5d0) then
                        nphys = nphys + 1                ! 安定: 正ノルムのみ
                    end if
                end do
                if (nphys == 0 .and. nraw > 0) then
                    ! ゼロモード群: ジョルダン対なので raw/2 が破れた対称性の数
                    print '(F14.6,I8,I10,A)', aref, nraw, nraw/2, &
                        "   Goldstone (broken symmetries)"
                else if (aimag(d_ev(srt(g0))) > 1.0d-6 .or. &
                         aimag(d_ev(srt(g0))) < -1.0d-6) then
                    print '(F14.6,I8,I10,A)', aref, nraw, nphys, &
                        "   dynamically unstable"
                else
                    print '(F14.6,I8,I10,A)', aref, nraw, nphys, &
                        "   stable quasiparticle"

                    ! ======================================================
                    !  ★安定な縮退多重項について、部分空間の中で J_z を
                    !    対角化して m_J を特定し、同時に固有ベクトルが
                    !    本当に nphys 本独立かを確認する。
                    !
                    !  やること (詳細は degenerate_mJ のコメント):
                    !    1. tau_z 計量の Gram 行列の固有値を見る
                    !       -> 全部 0 から離れていれば nphys 本は一次独立
                    !       -> 0 に近いものがあれば ARPACK が重複した
                    !          ベクトルを返している (縮退度の過大評価)
                    !    2. その部分空間の中で J を対角化 -> m_J
                    !
                    !  個々のモードの q_u は ARPACK が返す任意基底に依存する
                    !  ので意味を持たないが、ここで得る m_J は基底の取り方に
                    !  依らない (部分空間そのものの性質)。
                    ! ======================================================
                    if (nphys >= 1) then
                        block
                            integer :: dd2, ii2, lst(NEV)
                            real(8) :: gramv(NEV), mjv(NEV)
                            logical :: okj
                            ! この群の「正ノルム」モードだけ集める
                            dd2 = 0
                            do ii2 = 1, nconv
                                if (abs(abs(d_ev(ii2)) - aref) <= &
                                    DEGEN_TOL*max(aref,1.0d-8) .and. &
                                    tz_n(ii2) > 0.5d0) then
                                    dd2 = dd2 + 1
                                    lst(dd2) = ii2
                                end if
                            end do
                            if (dd2 >= 1) then
                                call degenerate_mJ(z_evec, lst, dd2, &
                                                   gramv, mjv, okj)
                                if (okj) then
                                    print '(A,10F8.4)', &
                                        "        Gram eigenvalues (独立性) =", &
                                        (gramv(ii2), ii2=1,min(dd2,10))
                                    print '(A,10F8.3)', &
                                        "        m_J (部分空間で J_z 対角化) =", &
                                        (mjv(ii2), ii2=1,min(dd2,10))
                                else
                                    print '(A)', "        [!] J_z 対角化に失敗"// &
                                        " (Gram 行列が特異 = ベクトルが一次従属)"
                                end if
                            end if
                        end block
                    end if
                end if
            end do
        end block

        ! ---- ファイル出力 ----
        write(30,'(3ES23.14,2I6)', advance='no') gd_val, Bfield, mu_chem, nconv, n_null
        do kk = 1, nconv
            j = srt(kk)
            write(30,'(2ES23.14,5ES16.7,6I5,3ES14.5,ES13.4,I5,I3)', advance='no') &
                real(d_ev(j)), aimag(d_ev(j)), tz_n(j), q_u(j), sd_u(j), q_v(j), ng_w(j), &
                mL_all(1,j), mL_all(2,j), mL_all(3,j), &
                mLv_all(1,j), mLv_all(2,j), mLv_all(3,j), &
                wgt_all(1,j), wgt_all(2,j), wgt_all(3,j), &
                res_rel(j), rnk(phs(j)), merge(1,0,zeronorm(j))
        end do
        write(30,*)
        flush(30)

        ! ================================================================
        !  [4] 固有ベクトル (u,v) のバイナリ保存
        !
        !  形式 (unformatted stream, little endian):
        !     int32   magic = 20260729
        !     int32   nx, ny, nz, ncomp, nsave
        !     real8   L, gd_val, mu_chem, Bfield
        !     cplx16  omega(nsave)
        !     cplx16  uv(nsave, 2, ncomp, nx, ny, nz)   ! 2: 1=u, 2=v
        ! ================================================================
        if (SAVE_EIGVEC) then
            block
                integer :: nsave, ks
                nsave = min(N_SAVE_MODES, nconv)
                write(fname,'(A,I0,A)') "bdgmode_gd", int(gd_val*1000), ".bin"
                open(42, file=trim(fname), form='unformatted', access='stream', &
                     status='replace')
                write(42) int(20260729,4)
                write(42) int(nx,4), int(ny,4), int(nz,4), int(ncomp,4), int(nsave,4)
                write(42) L, gd_val, mu_chem, Bfield
                do ks = 1, nsave
                    write(42) d_ev(srt(ks))
                end do
                do ks = 1, nsave
                    write(42) z_evec(:, srt(ks))
                end do
                close(42)
                print '(A,A,A,I0,A)', "     [eigvec] wrote ", trim(fname), &
                    "  (", nsave, " modes, u and v)"
            end block
        end if

        ! ================================================================
        !  [5] 逆巻き構造の出力
        !
        !  ルートBでは f が実数だったため、m_L=-1 と m_L=+1 に方位角射影して
        !  逆巻き構造を人工的に再構成する必要があった。ルートAでは u が
        !  複素のまま得られているので、z=0 断面をそのまま書き出せばよい。
        !  位相をプロットすれば
        !     u_{+1} ~ e^{-i phi} (時計回り),  u_{-1} ~ e^{+i phi} (反時計回り)
        !  が直接見える (m_J = 0 のモードの場合)。
        ! ================================================================
        if (OUTPUT_REVWIND) then
            block
                integer :: kbest, iz0, ix3, iy3
                real(8) :: xx, yy
                complex(8) :: up(nx,ny,nz,ncomp), vp(nx,ny,nz,ncomp)

                ! 最も不安定なモード = 並べ替え後の先頭 (Im最大)
                kbest = srt(1)
                if (aimag(d_ev(kbest)) > 1.0d-6) then
                    call unpack_uv(z_evec(:,kbest), up, vp)
                    iz0 = nz/2+1

                    ! ======================================================
                    !  ★定常状態からの「揺らぎの波動関数」を組み立てる
                    !
                    !  ansatz (モジュール冒頭参照):
                    !     psi_m(r,t) = e^{-i mu t}[ psi0_m
                    !                    + u_m e^{-i omega t}
                    !                    + v_m^* e^{+i omega^* t} ]
                    !  なので、定常状態からのズレ (揺らぎ) は t=0 で
                    !
                    !     dpsi_m(r) = u_m(r) + conjg( v_m(r) )
                    !
                    !  となる。これを sqrt(n_m) e^{i theta_m} と読めば、
                    !  各スピン成分の振幅と位相が得られる。
                    !
                    !  omega = i*gamma (純虚数) の不安定モードでは
                    !  e^{-i omega t} = e^{+i omega^* t} = e^{gamma t} なので
                    !  両項が同じ率で育ち、dpsi の「形」は時間によらない。
                    !  したがって t=0 の断面が構造をそのまま表す。
                    !
                    !  ★注意: u だけの位相と dpsi の位相は別物である。
                    !    m_L の判定には u だけで足りるが (winding_spectrum)、
                    !    物理的な揺らぎの姿を見るにはこちらを使う。
                    ! ======================================================
                    write(fname,'(A,I0,A)') "revwind_uv_gd", int(gd_val*1000), ".txt"
                    open(41, file=trim(fname), status='replace')
                    write(41,'(A)') "# x  y  Re(u+1) Im(u+1)  Re(u0) Im(u0)"// &
                                    "  Re(u-1) Im(u-1)"// &
                                    "  Re(dpsi+1) Im(dpsi+1)  Re(dpsi0) Im(dpsi0)"// &
                                    "  Re(dpsi-1) Im(dpsi-1)"
                    write(41,'(A)') "#   u     : Bogoliubov 振幅 u_m そのもの"
                    write(41,'(A)') "#   dpsi  : 定常状態からの揺らぎ "// &
                                    "dpsi_m = u_m + conjg(v_m)"
                    write(41,'(A,ES14.6,A,2ES14.6)') "# gd=", gd_val, "  omega=", &
                        real(d_ev(kbest)), aimag(d_ev(kbest))
                    write(41,'(A,3I4,A,F9.4)') "# mL(+1,0,-1)=", mL_all(1,kbest), &
                        mL_all(2,kbest), mL_all(3,kbest), "   q_u=", q_u(kbest)
                    do iy3 = 1, ny
                        do ix3 = 1, nx
                            xx = xg(ix3); yy = yg(iy3)
                            write(41,'(14ES16.7)') xx, yy,                        &
                                real(up(ix3,iy3,iz0,1)), aimag(up(ix3,iy3,iz0,1)),&
                                real(up(ix3,iy3,iz0,2)), aimag(up(ix3,iy3,iz0,2)),&
                                real(up(ix3,iy3,iz0,3)), aimag(up(ix3,iy3,iz0,3)),&
                                ! dpsi_m = u_m + conjg(v_m)
                                real (up(ix3,iy3,iz0,1) + conjg(vp(ix3,iy3,iz0,1))), &
                                aimag(up(ix3,iy3,iz0,1) + conjg(vp(ix3,iy3,iz0,1))), &
                                real (up(ix3,iy3,iz0,2) + conjg(vp(ix3,iy3,iz0,2))), &
                                aimag(up(ix3,iy3,iz0,2) + conjg(vp(ix3,iy3,iz0,2))), &
                                real (up(ix3,iy3,iz0,3) + conjg(vp(ix3,iy3,iz0,3))), &
                                aimag(up(ix3,iy3,iz0,3) + conjg(vp(ix3,iy3,iz0,3)))
                        end do
                    end do
                    close(41)
                    print '(A,A)', "     [revwind] wrote ", trim(fname)
                    print '(A)',   "        (u_m と dpsi_m = u_m + conjg(v_m) の両方)"
                end if
            end block
        end if

    end do

    close(30)
    close(31)
    print *, ""
    print *, " Done -> spinor_bdg_scan_uv_gd=0.txt"

    deallocate(Psi, v_arn, workd, workl, resid, workev, rwork, sel)
    deallocate(d_ev, z_evec, vec, Mvec, resid_save)
    deallocate(tz_n, tot_n, q_u, sd_u, q_v, sd_v, res_rel, ng_w)
    deallocate(mL_all, mLv_all, wgt_all, phs, srt, rnk, zeronorm)
    deallocate(cnj, cnorm)

end program spinor_bdg_main_uv