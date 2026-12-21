# -*- coding: utf-8 -*-
"""
Спектрометр Черни-Тернера: расчёт ряда решёток по НАЧАЛУ диапазона.

Ввод: начало диапазона lambda_min (коротковолновый край на детекторе),
число фотоячеек и размер одной фотоячейки. Зеркала зафиксированы ->
полный угол отклонения C = phi + phi' постоянен, поэтому phi' = C - phi.
Для каждой решётки программа подбирает угол падения phi так, чтобы
коротковолновый край попал точно на lambda_min:

    lambda_min = d*(sin(phi' - theta_e) - sin(phi)),  theta_e = arctan(W/2f2)

затем вычисляются:
    lambda0    = d*(sin(phi') - sin(phi))                 (центр поля)
    lambda_max = d*(sin(phi' + theta_e) - sin(phi)) * K   (запас верхней границы)
    дисперсия  d(lambda)/dx = d*cos(phi') / (|m|*f2)
    разрешение = K_ячеек * дисперсия * размер фотоячейки,
        K_ячеек = 3, если фотоячейка < 10 мкм, иначе 2,5;
        в таблице разрешение приводится для точки наибольшей дисперсии
        (коротковолновый край, lambda_min)

График: разрешение (нм) от длины волны для всех решёток.

Запуск: python grating_series_gui.py  (или двойной клик)
Консольный режим: python grating_series_gui.py --console
"""

import math
import sys

# ==================== ПАРАМЕТРЫ ПРИБОРА ====================
F2_MM      = 100.0    # фокусное расстояние камерного зеркала, мм
C_FULL_DEG = 34.424   # полный угол отклонения phi + phi' (град)
ORDER      = -1       # порядок дифракции (минус первый)
GRATINGS   = [300, 400, 600, 1200, 1500, 1800, 2000]   # штр/мм
PIX_COUNT   = 4096    # число фотоячеек по дисперсионному направлению
PIX_SIZE_UM = 7.0     # размер одной фотоячейки, мкм
# Запас верхней границы: lam_max = край детектора * K
LAM_TOP_FACTORS = {300: 1.017, 400: 1.012, 600: 1.006, 1200: 1.005,
                   1500: 1.003, 1800: 1.003, 2000: 1.003}
LAM_TOP_FACTOR_DEFAULT = 1.015
# ============================================================

C = C_FULL_DEG


# ------------------------ расчётная часть ------------------------

def parse_float(s):
    return float(s.strip().replace(",", "."))


def res_factor(pix_um):
    """Сколько фотоячеек считать за элемент разрешения."""
    return 3.0 if pix_um < 10.0 else 2.5


def fac_str(fac):
    return ("%g" % fac).replace(".", ",")


def top_factor(gr_mm):
    return LAM_TOP_FACTORS.get(gr_mm, LAM_TOP_FACTOR_DEFAULT)


def top_factors_note():
    parts = []
    for gr, f in sorted(LAM_TOP_FACTORS.items()):
        parts.append("%g штр/мм +%s%%" % (gr, ("%g" % ((f - 1.0) * 100)).replace(".", ",")))
    parts.append("остальные +%s%%" % (("%g" % ((LAM_TOP_FACTOR_DEFAULT - 1.0) * 100)).replace(".", ",")))
    return ", ".join(parts)


def solve_phi(gr_mm, lam_min, theta_e):
    """Подбор phi, при котором коротковолновый край = lam_min.
    Возвращает (phi или None, lam_top - максимальное возможное начало)."""
    d = 1e6 / gr_mm
    phi_lo = C + theta_e - 90.0   # ниже - длинноволновый край уходит за 90 град
    phi_hi = C - theta_e          # выше - lambda_min < 0 (нулевой порядок на детекторе)
    lam_top = d * (math.sin(math.radians(90.0 - 2.0 * theta_e)) -
                   math.sin(math.radians(phi_lo)))
    if lam_min > lam_top or lam_min <= 0:
        return None, lam_top

    def g(phi):
        return (d * (math.sin(math.radians(C - phi - theta_e)) -
                     math.sin(math.radians(phi))) - lam_min)

    lo, hi = phi_lo, phi_hi       # g(lo) >= 0, g(hi) < 0, монотонно убывает
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), lam_top


def calc_series(gratings, lam_min, pix_count=PIX_COUNT, pix_um=PIX_SIZE_UM):
    """Расчёт для списка решёток. Возвращает список словарей."""
    det_w_mm = pix_count * pix_um * 1e-3
    theta_e = math.degrees(math.atan((det_w_mm / 2.0) / F2_MM))
    fac = res_factor(pix_um)
    pix_mm = pix_um * 1e-3
    results = []
    for gr in gratings:
        d = 1e6 / gr
        phi, lam_top = solve_phi(gr, lam_min, theta_e)
        if phi is None:
            results.append({"gr": gr, "d_nm": d, "error": lam_top})
            continue

        phi_out = C - phi
        lam0 = d * (math.sin(math.radians(phi_out)) - math.sin(math.radians(phi)))
        lam_max = d * (math.sin(math.radians(phi_out + theta_e)) -
                       math.sin(math.radians(phi))) * top_factor(gr)

        disp = d * math.cos(math.radians(phi_out)) / (abs(ORDER) * F2_MM)
        # дисперсия в точке наибольшей дисперсии (коротковолновый край)
        disp_lmin = d * math.cos(math.radians(phi_out - theta_e)) / (abs(ORDER) * F2_MM)
        dlam_pix = disp * pix_mm
        res = fac * disp_lmin * pix_mm

        warns = []
        if phi_out + theta_e > 89.5:
            warns.append("длинноволновый край близок к скользящему (phi'+theta_e ~ 90)")
        if phi_out - theta_e > 89.5:
            warns.append("коротковолновый край близок к скользящему")

        results.append({
            "gr": gr, "d_nm": d, "phi": phi, "phi_out": phi_out,
            "lam_min": lam_min, "lam0": lam0, "lam_max": lam_max,
            "disp": disp, "disp_lmin": disp_lmin, "dlam_pix": dlam_pix,
            "res": res, "fac": fac, "pix_mm": pix_mm,
            "theta_e": theta_e, "det_w_mm": det_w_mm,
            "warns": warns,
        })
    return results


def resolution_points(r, n=400):
    """Кривая разрешения (нм) по диапазону [lam_min, lam_max]."""
    d_nm = r["d_nm"]
    phi_rad = math.radians(r["phi"])
    fac = r["fac"]
    pix_mm = r["pix_mm"]
    lams, rs = [], []
    for i in range(n):
        lam = r["lam_min"] + (r["lam_max"] - r["lam_min"]) * i / (n - 1)
        s = lam / d_nm + math.sin(phi_rad)
        s = min(1.0, max(-1.0, s))
        disp = d_nm * math.cos(math.asin(s)) / (abs(ORDER) * F2_MM)
        rs.append(fac * disp * pix_mm)
        lams.append(lam)
    return lams, rs


def format_table(results, lam_min, pix_count=PIX_COUNT, pix_um=PIX_SIZE_UM):
    fac = res_factor(pix_um)
    det_w = pix_count * pix_um * 1e-3
    lines = []
    lines.append("Начало диапазона: %.1f нм   (C = %.3f град, порядок %d)" %
                 (lam_min, C, ORDER))
    lines.append("Детектор: %d фотоячеек x %s мкм (поле %.2f мм)" %
                 (pix_count, ("%g" % pix_um).replace(".", ","), det_w))
    lines.append("Разрешение: %s фотоячейки (фотоячейка < 10 мкм - 3, иначе 2,5);"
                 " в таблице - точка наибольшей дисперсии (lambda_min)" % fac_str(fac))
    lines.append("Верхняя граница: %s" % top_factors_note())
    lines.append("")
    lines.append("%-8s %-19s %-11s %-9s" %
                 ("штр/мм", "лmin-лmax, нм", "дисп, нм/мм", "разр., нм"))
    for r in results:
        if "error" in r:
            lines.append("%-8s  НАЧАЛО НЕДОСТИЖИМО (макс. %.0f нм)" %
                         (("%g" % r["gr"]), r["error"]))
            continue
        rng = "%.1f - %.1f" % (r["lam_min"], r["lam_max"])
        lines.append("%-8s %-19s %-11.3f %-9.3f" %
                     (("%g" % r["gr"]), rng, r["disp"], r["res"]))
        if r["warns"]:
            lines.append("         примечание: %s" % "; ".join(r["warns"]))
    return "\n".join(lines)


# ------------------------ графика ------------------------

MPL_QT = False
try:
    import matplotlib
    matplotlib.use("QtAgg")
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    MPL_QT = True
except Exception:
    FigureCanvasQTAgg = None

if FigureCanvasQTAgg is not None:
    class SquareCanvas(FigureCanvasQTAgg):
        """Канва, которая всегда остаётся квадратом по размеру родителя."""
        def resizeEvent(self, ev):
            par = self.parentWidget()
            if par is not None:
                s = max(10, min(par.width(), par.height()))
                if self.width() != s or self.height() != s:
                    self.setFixedSize(s, s)
            super().resizeEvent(ev)

COLORS = ["#1a6fa8", "#c0392b", "#2e8b57", "#8e44ad",
          "#e67e22", "#16a085", "#7f8c8d"]


def make_figure(results, lam_min):
    """Одна панель: разрешение (нм) от длины волны. Легенда - под графиком."""
    from matplotlib.figure import Figure
    from matplotlib.ticker import MultipleLocator
    ok = [r for r in results if "error" not in r]
    fac = ok[0]["fac"] if ok else 3.0
    fig = Figure(figsize=(6.6, 6.6), dpi=100)
    ax = fig.add_axes([0.075, 0.34, 0.90, 0.58])

    rmax = 0.0
    for i, r in enumerate(ok):
        lams, rs = resolution_points(r)
        rmax = max(rmax, max(rs))
        ax.plot(lams, rs, color=COLORS[i % len(COLORS)], lw=1.8,
                label="%g штр/мм: %.0f - %.0f нм" % (r["gr"], r["lam_min"], r["lam_max"]))

    if ok:
        xmax = max(r["lam_max"] for r in ok)
        ax.set_xlim(lam_min * 0.92, xmax * 1.03)
        ax.set_ylim(0.0, rmax * 1.12)
        ax.axvline(lam_min, color="#c0392b", lw=1.2, ls="--")
        ax.text(lam_min, rmax * 0.55, " %.0f нм" % lam_min,
                color="#c0392b", fontsize=8, va="center", ha="left",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.6, pad=1.0))

    ax.xaxis.set_major_locator(MultipleLocator(50))
    ax.xaxis.set_minor_locator(MultipleLocator(10))
    ax.grid(True, which="major", alpha=0.35)
    ax.grid(True, which="minor", alpha=0.12)
    ax.set_xlabel("Длина волны, нм", fontsize=9)
    ax.set_title("Разрешение (%s фотоячейки), нм" % fac_str(fac),
                 fontsize=10, pad=10)
    ax.tick_params(labelsize=8)

    if ok:
        fig.legend(loc="lower center", bbox_to_anchor=(0.5, 0.02), ncol=2,
                   fontsize=8, frameon=True, framealpha=0.9,
                   title="решётка: диапазон", title_fontsize=8)
    return fig




# ------------------------ интерфейс (Qt) ------------------------

def _qt():
    """Первым пробуем PySide6, затем PyQt5."""
    try:
        import PySide6.QtWidgets as W          # noqa: F401
        import PySide6.QtCore as C2
        import PySide6.QtGui as G
        return W, C2, G, "PySide6"
    except ImportError:
        pass
    try:
        from PyQt5 import QtWidgets as W, QtCore as C2, QtGui as G
        return W, C2, G, "PyQt5"
    except ImportError:
        return None


def run_gui():
    qt = _qt()
    if qt is None:
        print("Не найден Qt. Установите:  pip install PySide6")
        return
    W, C2, G, qtname = qt

    MONO = "Consolas"

    app = W.QApplication(sys.argv)
    app.setApplicationDisplayName("Черни-Тернер")

    win = W.QMainWindow()
    win.setWindowTitle("Черни-Тернер: ряд решёток по началу диапазона")
    win.resize(1180, 740)
    win.setMinimumSize(980, 620)

    central = W.QWidget()
    win.setCentralWidget(central)
    root = W.QHBoxLayout(central)
    root.setContentsMargins(8, 8, 8, 4)
    root.setSpacing(8)

    # ---------- левая панель ----------
    panel = W.QFrame()
    panel.setFrameShape(W.QFrame.StyledPanel)
    panel.setFixedWidth(210)
    pbox = W.QVBoxLayout(panel)
    pbox.setContentsMargins(10, 10, 10, 10)
    pbox.setSpacing(8)

    title = W.QLabel("<b>Параметры</b>")
    pbox.addWidget(title)

    form = W.QFormLayout()
    form.setSpacing(6)
    form.setLabelAlignment(C2.Qt.AlignLeft)

    e_lam = W.QLineEdit("415")
    e_cnt = W.QLineEdit("4096")
    e_sz  = W.QLineEdit("7.0")
    for e in (e_lam, e_cnt, e_sz):
        e.setFixedWidth(90)
    form.addRow("Начало, нм:", e_lam)
    form.addRow("Фотоячеек:", e_cnt)
    form.addRow("Фотоячейка, мкм:", e_sz)

    # Решётка: список, но в поле можно впечатать произвольное число штрихов/мм.
    # "Все решётки" (или пустой ввод) - расчёт по всему ряду.
    cb_gr = W.QComboBox()
    cb_gr.setEditable(True)
    no_insert = getattr(W.QComboBox, "NoInsert", None)
    if no_insert is not None:
        cb_gr.setInsertPolicy(no_insert)
    cb_gr.addItem("Все решётки")
    for g_ in GRATINGS:
        cb_gr.addItem("%g штр/мм" % g_)
    cb_gr.setFixedWidth(90)
    form.addRow("Решётка:", cb_gr)
    pbox.addLayout(form)

    btn = W.QPushButton("Рассчитать")
    btn.setDefault(True)
    btn.setMinimumHeight(30)
    pbox.addWidget(btn)

    pbox.addSpacing(10)
    lbl_dev = W.QLabel("Параметры прибора\nf2 = %.0f мм\nC = %.3f град\nпорядок %d"
                       % (F2_MM, C, ORDER))
    lbl_dev.setStyleSheet("color: #666666;")
    pbox.addWidget(lbl_dev)
    pbox.addStretch(1)

    root.addWidget(panel)

    # ---------- сплиттер: таблица | график ----------
    splitter = W.QSplitter(C2.Qt.Horizontal)
    splitter.setChildrenCollapsible(False)
    root.addWidget(splitter, 1)

    # левая часть сплиттера: сводка + таблица
    tab_widget = W.QWidget()
    tvbox = W.QVBoxLayout(tab_widget)
    tvbox.setContentsMargins(0, 0, 0, 0)
    tvbox.setSpacing(4)

    lbl_sum = W.QLabel("")
    lbl_sum.setFont(G.QFont(MONO, 8))
    lbl_sum.setStyleSheet("color: #444444;")
    lbl_sum.setTextInteractionFlags(C2.Qt.TextSelectableByMouse)
    lbl_sum.setWordWrap(True)
    tvbox.addWidget(lbl_sum)

    table = W.QTableWidget(0, 4)
    table.setHorizontalHeaderLabels(["штр/мм", "λmin–λmax, нм",
                                     "дисп, нм/мм", "разр., нм"])
    table.verticalHeader().setVisible(False)
    table.setEditTriggers(W.QAbstractItemView.NoEditTriggers)
    table.setSelectionBehavior(W.QAbstractItemView.SelectRows)
    table.setAlternatingRowColors(True)
    table.horizontalHeader().setStretchLastSection(True)
    tvbox.addWidget(table)
    splitter.addWidget(tab_widget)

    # правая часть сплиттера: график
    plot_widget = W.QWidget()
    pvbox = W.QVBoxLayout(plot_widget)
    pvbox.setContentsMargins(0, 0, 0, 0)
    plot_host = W.QFrame()
    plot_host.setFrameShape(W.QFrame.StyledPanel)
    pvbox.addWidget(plot_host)
    plot_box = W.QVBoxLayout(plot_host)
    plot_box.setContentsMargins(2, 2, 2, 2)
    splitter.addWidget(plot_widget)

    splitter.setSizes([470, 700])

    win.statusBar().showMessage("Готово (Qt: %s)" % qtname)

    # ---------- пересчёт ----------
    def grating_from_combo():
        """'Все решётки' (или пусто) - весь ряд; иначе произвольное число штрихов/мм.
        Возвращает (список решёток, ''). Список None - ошибочный ввод."""
        text = cb_gr.currentText().strip()
        low = text.lower()
        if not text or low.startswith("все") or low.startswith("всё"):
            return list(GRATINGS), ""
        t = text.replace("штр/мм", "").replace(",", ".").strip()
        try:
            val = float(t)
        except ValueError:
            return None, text
        if val <= 0:
            return None, text
        return [val], ""

    def do_calc():
        # --- ввод ---
        try:
            lam_min = parse_float(e_lam.text())
        except ValueError:
            W.QMessageBox.warning(win, "Ошибка ввода",
                                  "Введите начало диапазона числом, например 415 или 415,5")
            return
        if lam_min <= 0:
            W.QMessageBox.warning(win, "Ошибка ввода",
                                  "Начало диапазона должно быть положительным числом.")
            return
        try:
            pix_count = int(e_cnt.text().strip())
            pix_um = parse_float(e_sz.text())
        except ValueError:
            W.QMessageBox.warning(win, "Ошибка ввода",
                                  "Фотоячеек - целое число, размер - число (7 или 7,5)")
            return
        if pix_count <= 0 or pix_um <= 0:
            W.QMessageBox.warning(win, "Ошибка ввода",
                                  "Число и размер фотоячеек должны быть положительными.")
            return

        gratings, _bad = grating_from_combo()
        if gratings is None:
            W.QMessageBox.warning(win, "Ошибка ввода",
                                  "Решётка: введите число штрихов на мм "
                                  "(например 600 или 750) либо «Все решётки».")
            return

        results = calc_series(gratings, lam_min, pix_count, pix_um)

        # --- сводка ---
        fac = res_factor(pix_um)
        det_w = pix_count * pix_um * 1e-3
        lbl_sum.setText(
            "Начало диапазона: %.1f нм   (C = %.3f град, порядок %d)\n"
            "Детектор: %d фотоячеек × %s мкм (поле %.2f мм)\n"
            "Разрешение: %s фотоячейки; в таблице - точка наибольшей дисперсии (λmin)"
            % (lam_min, C, ORDER, pix_count,
               ("%g" % pix_um).replace(".", ","), det_w, fac_str(fac)))

        # --- таблица ---
        table.setSortingEnabled(False)
        table.setRowCount(0)
        n_err = 0
        for r in results:
            row = table.rowCount()
            table.insertRow(row)
            if "error" in r:
                cells = ["%g" % r["gr"],
                         "недостижимо (макс. %.0f нм)" % r["error"], "", ""]
                n_err += 1
            else:
                cells = ["%g" % r["gr"],
                         "%.1f – %.1f" % (r["lam_min"], r["lam_max"]),
                         "%.3f" % r["disp"],
                         "%.3f" % r["res"]]
            for col, text in enumerate(cells):
                it = W.QTableWidgetItem(text)
                if col == 0:
                    it.setTextAlignment(C2.Qt.AlignCenter)
                table.setItem(row, col, it)
            if "error" in r:
                red = G.QColor("#fdecea")
                for col in range(4):
                    table.item(row, col).setBackground(red)
        table.resizeColumnsToContents()

        # --- график ---
        while plot_box.count():
            item = plot_box.takeAt(0)
            w = item.widget()
            if w is not None:
                w.deleteLater()
        if MPL_QT:
            canvas = SquareCanvas(make_figure(results, lam_min))
            plot_box.addWidget(canvas, 0,
                               C2.Qt.AlignHCenter | C2.Qt.AlignVCenter)
        else:
            msg = W.QLabel("matplotlib не найден - график недоступен.\n"
                           "Таблица рассчитана и показана слева.")
            msg.setAlignment(C2.Qt.AlignCenter)
            plot_box.addWidget(msg)
        plot_box.addStretch(1)

        if gratings == list(GRATINGS):
            txt = "рассчитано решёток: %d" % len(results)
        else:
            txt = "решётка: %g штр/мм; рассчитано: %d" % (gratings[0], len(results))
        if n_err:
            txt += ", недостижимое начало: %d" % n_err
        n_warn = sum(1 for r in results if r.get("warns"))
        if n_warn:
            txt += ", предупреждений: %d" % n_warn
        win.statusBar().showMessage(txt)

    btn.clicked.connect(do_calc)
    for e in (e_lam, e_cnt, e_sz):
        e.returnPressed.connect(do_calc)
    le_gr = cb_gr.lineEdit()
    if le_gr is not None:
        le_gr.returnPressed.connect(do_calc)

    do_calc()   # стартовый расчёт
    win.show()
    sys.exit(app.exec_() if hasattr(app, "exec_") else app.exec())


def run_console():
    print("=" * 72)
    print("  Черни-Тернер: ряд решёток по началу диапазона")
    print("  Пустой ввод или q - выход")
    print("=" * 72)
    while True:
        print()
        try:
            line = input("Начало диапазона lambda_min, нм: ")
        except EOFError:
            break
        t = line.strip().lower()
        if t in ("", "q", "й", "quit", "exit"):
            break
        try:
            lam_min = parse_float(line)
        except ValueError:
            print("  ! Не понял число (например 415 или 415,5)")
            continue
        if lam_min <= 0:
            print("  ! Начало диапазона должно быть положительным.")
            continue
        res = calc_series(GRATINGS, lam_min)
        print()
        print(format_table(res, lam_min))

    print()
    print("Выход.")


if __name__ == "__main__":
    try:
        if "--console" in sys.argv or "-c" in sys.argv:
            run_console()
        else:
            run_gui()
    except Exception:
        import traceback
        traceback.print_exc()
        try:
            input("\nНажмите Enter для выхода...")
        except EOFError:
            pass
