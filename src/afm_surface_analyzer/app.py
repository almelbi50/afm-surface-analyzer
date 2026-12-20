# ==============================================================================
# Phy-Lab AFM Surface Analyzer — desktop application (Windows)
# phy-lab.com
#
# A Tkinter front-end for afm_surface_analyzer.core (same analysis engine as the Colab tool).
# Run:    afm-surface-analyzer-gui   (or python -m afm_surface_analyzer.app)
# Build:  python packaging/build_exe.py
# ==============================================================================

import os, sys, re, webbrowser, traceback
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import tkinter.font as tkfont

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

try:
    from . import core
except ImportError:          # run as a plain script / PyInstaller entry point
    from afm_surface_analyzer import core

APP_NAME = "Phy-Lab AFM Surface Analyzer"
P = core.PHY
LEVELS = [("مستوى من الدرجة الأولى", "plane"), ("سطح من الدرجة الثانية", "poly2"), ("دون تسوية", "none")]
ZUNITS = [("من الملف", ""), ("nm", "nm"), ("µm", "um"), ("m", "m"), ("Å", "a")]


def resource(*parts):
    base = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(base, *parts)


def register_private_fonts():
    """Make Tosh A available to Tk for this process only (no installation)."""
    if sys.platform != "win32":
        return False
    import ctypes
    ok = False
    for f in ("ToshA-Regular.ttf", "ToshA-Bold.ttf"):
        path = resource("assets", f)
        if os.path.exists(path):
            ok |= bool(ctypes.windll.gdi32.AddFontResourceExW(path, 0x10, 0))   # FR_PRIVATE
    return ok


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title(f"{APP_NAME}  v{core.VERSION}")
        self.k = max(1.0, float(self.tk.call("tk", "scaling")) / (96 / 72))
        sw, sh = self.winfo_screenwidth(), self.winfo_screenheight()
        self.geometry(f"{min(self.px(1400), sw - 40)}x{min(self.px(900), sh - 80)}+20+10")
        self.minsize(min(self.px(1080), sw - 40), min(self.px(660), sh - 80))
        if self.px(1400) > sw or self.px(900) > sh:
            self.state("zoomed")
        self.configure(bg=P["paper"])
        try:
            self.iconbitmap(resource("assets", "phy-lab.ico"))
        except tk.TclError:
            pass
        fam = "Tosh A" if "Tosh A" in tkfont.families(self) else "Segoe UI"
        self.f_body = tkfont.Font(family=fam, size=10)
        self.f_bold = tkfont.Font(family=fam, size=10, weight="bold")
        self.f_head = tkfont.Font(family=fam, size=15, weight="bold")
        self.f_sec = tkfont.Font(family=fam, size=11, weight="bold")
        self.f_mono = tkfont.Font(family="Consolas", size=9)
        self.f_btn = tkfont.Font(family="Segoe UI Semibold", size=10)

        self.files = {}             # name -> bytes
        self.sources = {}           # name -> source text
        self.results = {}           # name -> analyze() result
        self.psd_lo = tk.StringVar(value=f"{core.PSD_FIT[0]:g}")
        self.psd_hi = tk.StringVar(value=f"{core.PSD_FIT[1]:g}")

        self._style()
        self._header()
        self._footer()
        body = tk.Frame(self, bg=P["paper"])
        body.pack(fill="both", expand=True)
        self._sidebar(body)
        self._main(body)
        self._set_status("ابدأ بإضافة ملف أو أكثر من ملفات المجهر")

    def px(self, v):
        return int(round(v * self.k))

    # ------------------------------------------------------------------ look
    def _style(self):
        st = ttk.Style(self)
        st.theme_use("clam")
        st.configure(".", background=P["paper"], foreground=P["ink"], font=self.f_body)
        st.configure("TNotebook", background=P["paper"], borderwidth=0)
        st.configure("TNotebook.Tab", padding=(16, 6), font=self.f_bold, background=P["mist"], foreground=P["ink"])
        st.map("TNotebook.Tab", background=[("selected", P["white"])])
        st.configure("Treeview", font=("Segoe UI", 9), rowheight=self.px(24), background=P["white"],
                     fieldbackground=P["white"], foreground=P["ink"])
        st.configure("Treeview.Heading", font=("Segoe UI", 9, "bold"), background=P["ink"], foreground=P["white"],
                     relief="flat")
        st.map("Treeview.Heading", background=[("active", P["deep"])])
        st.configure("TCombobox", fieldbackground=P["white"], padding=4)
        st.configure("TCheckbutton", background=P["white"], font=self.f_body)

    def _btn(self, parent, text, cmd, kind="primary"):
        colors = {"primary": (P["ink"], P["white"], P["deep"]),
                  "secondary": (P["white"], P["ink"], P["mist"]),
                  "accent": (P["steel"], P["white"], P["deep"])}[kind]
        return tk.Button(parent, text=text, command=cmd, bg=colors[0], fg=colors[1], activebackground=colors[2],
                         activeforeground=colors[1] if kind == "secondary" else P["white"], relief="flat",
                         bd=0, font=self.f_btn, cursor="hand2", padx=10, pady=5,
                         highlightthickness=1 if kind == "secondary" else 0, highlightbackground=P["rule"])

    def _entry(self, parent, var, width=None, justify="center"):
        return tk.Entry(parent, textvariable=var, width=width, font=self.f_mono, relief="flat", bg=P["haze"],
                        fg=P["ink"], highlightthickness=1, highlightbackground=P["rule"], justify=justify)

    def _header(self):
        h = tk.Frame(self, bg=P["ink"], height=self.px(74))
        h.pack(fill="x"); h.pack_propagate(False)
        try:
            self._logo = tk.PhotoImage(file=resource("assets", "phy-lab-logo-on-dark-96.png"))
            if self.k < 1.2:
                self._logo = self._logo.subsample(2, 2)
            tk.Label(h, image=self._logo, bg=P["ink"]).pack(side="right", padx=20)
        except tk.TclError:
            pass
        box = tk.Frame(h, bg=P["ink"]); box.pack(side="right", padx=6)
        tk.Label(box, text="تحليل صور مجهر القوة الذرية", font=self.f_head, fg=P["white"],
                 bg=P["ink"]).pack(anchor="e", pady=(12, 0))
        tk.Label(box, text=f"AFM Surface Analyzer  ·  v{core.VERSION}", font=self.f_body, fg=P["glow"],
                 bg=P["ink"]).pack(anchor="e")
        tk.Frame(self, bg=P["glow"], height=3).pack(fill="x")

    def _footer(self):
        f = tk.Frame(self, bg=P["white"], height=self.px(30), highlightthickness=1, highlightbackground=P["rule"])
        f.pack(side="bottom", fill="x"); f.pack_propagate(False)
        link = tk.Label(f, text="phy-lab.com", font=self.f_bold, fg=P["steel"], bg=P["white"], cursor="hand2")
        link.pack(side="left", padx=14)
        link.bind("<Button-1>", lambda e: webbrowser.open(core.SITE_URL))
        self.status = tk.Label(f, text="", font=self.f_body, fg=P["slate"], bg=P["white"], anchor="e")
        self.status.pack(side="right", padx=14, fill="x", expand=True)

    def _section(self, parent, text):
        tk.Label(parent, text=text, font=self.f_sec, fg=P["ink"], bg=P["white"], anchor="e").pack(
            fill="x", padx=16, pady=(9, 3))

    def _hint(self, parent, text):
        tk.Label(parent, text=text, font=self.f_body, fg=P["slate"], bg=P["white"], anchor="e",
                 justify="right").pack(fill="x", padx=16)

    def _row(self, parent, label, widget_fn):
        row = tk.Frame(parent, bg=P["white"]); row.pack(fill="x", padx=16, pady=2)
        tk.Label(row, text=label, font=self.f_body, fg=P["slate"], bg=P["white"], anchor="e").pack(side="right")
        w = widget_fn(row); w.pack(side="left")
        return w

    def _sidebar(self, body):
        side = tk.Frame(body, bg=P["white"], width=self.px(400), highlightthickness=1, highlightbackground=P["rule"])
        side.pack(side="right", fill="y"); side.pack_propagate(False)
        actions = tk.Frame(side, bg=P["white"]); actions.pack(side="bottom", fill="x", pady=(0, 12))
        tk.Frame(actions, bg=P["rule"], height=1).pack(fill="x", padx=16, pady=(0, 10))
        self._btn(actions, "تحليل", self.analyze, "primary").pack(fill="x", padx=16)
        row = tk.Frame(actions, bg=P["white"]); row.pack(fill="x", padx=16, pady=(8, 0))
        self._btn(row, "التقرير بالعربية", lambda: self.save_pdf("ar"), "accent").pack(side="right", fill="x",
                                                                                  expand=True)
        self._btn(row, "English report", lambda: self.save_pdf("en"), "accent").pack(side="left", fill="x",
                                                                                     expand=True, padx=(0, 6))
        row = tk.Frame(actions, bg=P["white"]); row.pack(fill="x", padx=16, pady=(8, 0))
        self._btn(row, "حفظ الرسم", self.save_png, "secondary").pack(side="right", fill="x", expand=True)
        self._btn(row, "حفظ الجداول", self.save_csv, "secondary").pack(side="left", fill="x", expand=True,
                                                                           padx=(0, 6))

        wrap = tk.Frame(side, bg=P["white"]); wrap.pack(fill="both", expand=True)
        cv = tk.Canvas(wrap, bg=P["white"], highlightthickness=0, bd=0)
        sb = ttk.Scrollbar(wrap, orient="vertical", command=cv.yview)
        cv.configure(yscrollcommand=sb.set)
        sb.pack(side="left", fill="y"); cv.pack(side="right", fill="both", expand=True)
        outer, side = side, tk.Frame(cv, bg=P["white"])
        win = cv.create_window((0, 0), window=side, anchor="nw")
        side.bind("<Configure>", lambda e: cv.configure(scrollregion=cv.bbox("all")))
        cv.bind("<Configure>", lambda e: cv.itemconfigure(win, width=e.width))
        cv.bind_all("<MouseWheel>", lambda e: cv.yview_scroll(-int(e.delta / 120), "units")
                    if str(e.widget).startswith(str(outer)) else None)
        self._section(side, "الملفات")
        row = tk.Frame(side, bg=P["white"]); row.pack(fill="x", padx=16)
        self._btn(row, "إضافة ملفات", self.add_files, "primary").pack(side="right")
        self._btn(row, "حذف المحدد", self.remove_selected, "secondary").pack(side="right", padx=6)
        lf = tk.Frame(side, bg=P["white"]); lf.pack(fill="x", padx=16, pady=6)
        self.listbox = tk.Listbox(lf, height=4, font=self.f_mono, bg=P["haze"], fg=P["ink"], relief="flat",
                                  selectbackground=P["steel"], selectforeground=P["white"], exportselection=False,
                                  highlightthickness=0, activestyle="none")
        self.listbox.pack(fill="x")
        self.listbox.bind("<<ListboxSelect>>", lambda e: self._show_source())
        tk.Label(side, text="gwy · spm · 001 · sdf · txt · xyz", font=self.f_mono, fg=P["slate"], bg=P["white"],
                 anchor="e").pack(fill="x", padx=16)
        tk.Label(side, text="مصدر العينة المحددة، ويظهر في التقرير", font=self.f_body, fg=P["slate"],
                 bg=P["white"], anchor="e").pack(fill="x", padx=16, pady=(6, 0))
        self.source_var = tk.StringVar()
        self._entry(side, self.source_var, justify="left").pack(fill="x", padx=16, ipady=4)
        self.source_var.trace_add("write", lambda *a: self._save_source())

        self._section(side, "المعالجة")
        self.level_var = tk.StringVar(value=LEVELS[0][0])
        self._row(side, "التسوية", lambda r: ttk.Combobox(r, textvariable=self.level_var, state="readonly",
                                                         values=[x[0] for x in LEVELS], width=22))
        self.rows_var = tk.BooleanVar(value=False)
        row = tk.Frame(side, bg=P["white"]); row.pack(fill="x", padx=16, pady=2)
        tk.Label(row, text="محاذاة الأسطر بالوسيط، لدرجات خطوط المسح", font=self.f_body, fg=P["slate"],
                 bg=P["white"]).pack(side="right")
        tk.Checkbutton(row, variable=self.rows_var, bg=P["white"], activebackground=P["white"]).pack(side="right")
        self.lcut = tk.StringVar(value="0"); self.scut = tk.StringVar(value="0")
        self._row(side, "مرشح التموج: طول القطع بالميكرومتر", lambda r: self._entry(r, self.lcut, 8))
        self._row(side, "مرشح الضجيج: طول القطع بالميكرومتر", lambda r: self._entry(r, self.scut, 8))
        self._hint(side, "الصفر يعني أن المرشح متوقف")

        self._section(side, "وحدات الملفات النصية")
        self.size_var = tk.StringVar(value="")
        self._row(side, "طول المسح بالميكرومتر", lambda r: self._entry(r, self.size_var, 8))
        self.zunit_var = tk.StringVar(value=ZUNITS[0][0])
        self._row(side, "وحدة الارتفاع", lambda r: ttk.Combobox(r, textvariable=self.zunit_var, state="readonly",
                                                               values=[x[0] for x in ZUNITS], width=10))
        self._hint(side, "اتركهما كما هما إذا كان الملف يحمل الأبعاد")

        self._section(side, "الحبيبات")
        self.grains_var = tk.BooleanVar(value=True)
        row = tk.Frame(side, bg=P["white"]); row.pack(fill="x", padx=16, pady=2)
        tk.Label(row, text="تحليل الحبيبات", font=self.f_body, fg=P["slate"], bg=P["white"]).pack(side="right")
        tk.Checkbutton(row, variable=self.grains_var, bg=P["white"], activebackground=P["white"]).pack(side="right")
        self.th_var = tk.StringVar(value="")
        self._row(side, "العتبة نسبة مئوية من مدى الارتفاع", lambda r: self._entry(r, self.th_var, 8))
        self._hint(side, "اتركها فارغة للعتبة التلقائية")
        self._btn(side, "إعدادات الطيف", self.open_settings, "secondary").pack(fill="x", padx=16, pady=(10, 0))

    def open_settings(self):
        d = tk.Toplevel(self); d.title("إعدادات الطيف"); d.configure(bg=P["white"]); d.transient(self)
        d.resizable(False, False)
        try:
            d.iconbitmap(resource("assets", "phy-lab.ico"))
        except tk.TclError:
            pass
        tk.Label(d, text="مدى ملاءمة الطيف، كنسبة من تردد نايكويست", font=self.f_sec, fg=P["ink"],
                 bg=P["white"]).pack(anchor="e", padx=20, pady=(16, 8))
        grid = tk.Frame(d, bg=P["white"]); grid.pack(fill="x", padx=20)
        for r, (lab, var) in enumerate((("البداية", self.psd_lo), ("النهاية", self.psd_hi))):
            tk.Label(grid, text=lab, font=self.f_body, fg=P["slate"], bg=P["white"], anchor="e").grid(
                row=r, column=1, sticky="e", pady=4)
            self._entry(grid, var, 8).grid(row=r, column=0, sticky="w", padx=(0, 12))
        tk.Label(d, text="القيم الافتراضية مناسبة لأغلب الصور", font=self.f_body, fg=P["slate"],
                 bg=P["white"]).pack(anchor="e", padx=20, pady=(4, 0))

        def ok():
            try:
                self._psd_range()
            except ValueError as e:
                messagebox.showerror("إعدادات", str(e), parent=d); return
            d.destroy()
        self._btn(d, "حفظ", ok, "primary").pack(fill="x", padx=20, pady=16)
        d.grab_set()

    def _main(self, body):
        main = tk.Frame(body, bg=P["paper"])
        main.pack(side="left", fill="both", expand=True, padx=12, pady=12)
        top = tk.Frame(main, bg=P["paper"]); top.pack(fill="x", pady=(0, 6))
        tk.Label(top, text="الملف المعروض", font=self.f_bold, fg=P["ink"], bg=P["paper"]).pack(side="right")
        self.show_var = tk.StringVar()
        self.show_cb = ttk.Combobox(top, textvariable=self.show_var, state="readonly", font=self.f_mono, width=48)
        self.show_cb.pack(side="right", padx=8)
        self.show_cb.bind("<<ComboboxSelected>>", lambda e: self._display())
        self.nb = ttk.Notebook(main); self.nb.pack(fill="both", expand=True)

        tab_plot = tk.Frame(self.nb, bg=P["white"]); self.nb.add(tab_plot, text="  الرسوم  ")
        self.fig = Figure(figsize=(13, 8.2), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=tab_plot)
        tb = NavigationToolbar2Tk(self.canvas, tab_plot, pack_toolbar=False)
        tb.configure(bg=P["white"]); tb.update()
        tb.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self._placeholder()

        tab_par = tk.Frame(self.nb, bg=P["white"]); self.nb.add(tab_par, text="  المعاملات  ")
        cols = ("meaning", "unit", "value", "sym")
        self.tree = ttk.Treeview(tab_par, columns=cols, show="headings", height=22)
        for c, h, w, a in zip(cols, ("المعنى", "الوحدة", "القيمة", "المعامل"), (520, 80, 140, 100),
                              ("e", "center", "center", "center")):
            self.tree.heading(c, text=h); self.tree.column(c, width=self.px(w), anchor=a)
        self.tree.tag_configure("odd", background=P["haze"])
        self.tree.pack(fill="both", expand=True, padx=10, pady=10)

        tab_cmp = tk.Frame(self.nb, bg=P["white"]); self.nb.add(tab_cmp, text="  مقارنة العينات  ")
        keys = ("Sa", "Sq", "Ssk", "Sku", "Sdq", "Sdr", "Sal", "H")
        self.cmp_keys = keys
        self.cmp = ttk.Treeview(tab_cmp, columns=("name",) + keys, show="headings", height=12)
        self.cmp.heading("name", text="Sample"); self.cmp.column("name", width=self.px(260), anchor="w")
        for k in keys:
            self.cmp.heading(k, text=k); self.cmp.column(k, width=self.px(90), anchor="center")
        self.cmp.tag_configure("odd", background=P["haze"])
        self.cmp.pack(fill="x", padx=10, pady=10)

        tab_log = tk.Frame(self.nb, bg=P["white"]); self.nb.add(tab_log, text="  المعالجة والتنبيهات  ")
        self.log = tk.Text(tab_log, font=self.f_mono, bg=P["paper"], fg=P["ink"], relief="flat", wrap="word",
                           padx=10, pady=8)
        self.log.pack(fill="both", expand=True, padx=10, pady=10)

    def _placeholder(self):
        self.fig.clear()
        ax = self.fig.add_subplot(111); ax.axis("off")
        from matplotlib.font_manager import FontProperties
        tosh = resource("assets", "ToshA-Regular.ttf")
        fp = FontProperties(fname=tosh, size=15) if os.path.exists(tosh) else FontProperties(size=15)
        ax.text(0.5, 0.55, core._ar("أضف ملفات المجهر، واختر المعالجة، ثم اضغط تحليل"), ha="center",
                fontproperties=fp, color=P["slate"], transform=ax.transAxes)
        ax.text(0.5, 0.45, "phy-lab.com", ha="center", fontsize=10, color=P["steel"], transform=ax.transAxes)
        self.canvas.draw_idle()

    def _set_status(self, s):
        self.status.config(text=s); self.update_idletasks()

    # ----------------------------------------------------------------- files
    def add_files(self):
        paths = filedialog.askopenfilenames(
            title="اختر ملفات المجهر",
            filetypes=[("AFM data", "*.gwy *.spm *.0* *.sdf *.txt *.asc *.csv *.dat *.xyz"), ("All files", "*.*")])
        for p in paths:
            with open(p, "rb") as fh:
                self.files[os.path.basename(p)] = fh.read()
        self._refresh_files()

    def remove_selected(self):
        for i in reversed(self.listbox.curselection()):
            name = self.listbox.get(i)
            self.files.pop(name, None); self.sources.pop(name, None); self.results.pop(name, None)
        self._refresh_files()

    def _refresh_files(self):
        self.listbox.delete(0, "end")
        for n in self.files:
            self.listbox.insert("end", n)
        if self.files:
            self.listbox.selection_set(0); self._show_source()
        self._set_status("حُمّلت الملفات، اختر المعالجة ثم اضغط تحليل" if self.files else "لا توجد ملفات")

    def _selected(self):
        sel = self.listbox.curselection()
        return self.listbox.get(sel[0]) if sel else None

    def _show_source(self):
        self._loading = True
        self.source_var.set(self.sources.get(self._selected(), ""))
        self._loading = False

    def _save_source(self):
        if getattr(self, "_loading", False):
            return
        n = self._selected()
        if n:
            self.sources[n] = self.source_var.get().strip()
            if n in self.results:
                self.results[n]["data"].source = self.sources[n]

    # -------------------------------------------------------------- analysis
    def _num(self, var, what, allow_blank=True):
        s = var.get().strip().replace("،", ".")
        if s == "" and allow_blank:
            return None
        try:
            return float(s)
        except ValueError:
            raise ValueError(f"{what}: اكتب رقمًا")

    def _psd_range(self):
        lo, hi = self._num(self.psd_lo, "بداية الطيف", False), self._num(self.psd_hi, "نهاية الطيف", False)
        if not (0 < lo < hi <= 0.5):
            raise ValueError("مدى الطيف يجب أن يكون بين الصفر ونصف، والبداية أصغر من النهاية")
        return lo, hi

    def _analysis_options(self):
        lc = self._num(self.lcut, "مرشح التموج") or 0.0
        sc = self._num(self.scut, "مرشح الضجيج") or 0.0
        th = self._num(self.th_var, "عتبة الحبيبات")
        return dict(level=dict(LEVELS)[self.level_var.get()], align_rows=self.rows_var.get(),
                    l_cutoff_um=max(0.0, lc), s_cutoff_um=max(0.0, sc), psd_fit=self._psd_range(),
                    grains=self.grains_var.get(), grain_threshold="otsu" if th is None else th)

    def analyze(self):
        if not self.files:
            messagebox.showinfo("لا ملفات", "أضف ملفًا واحدًا على الأقل."); return
        try:
            o = self._analysis_options()
            size = self._num(self.size_var, "طول المسح")
        except ValueError as e:
            messagebox.showerror("إعدادات", str(e)); return
        zu = dict(ZUNITS)[self.zunit_var.get()] or None
        self.config(cursor="watch"); self._set_status("جارٍ التحليل")
        self.results, bad = {}, []
        try:
            for name, content in self.files.items():
                self._set_status(f"جارٍ تحليل {len(self.results) + 1} من {len(self.files)}")
                try:
                    d = core.read_afm(name, content, size, zu)
                    d.source = self.sources.get(name, "")
                    self.results[name] = core.analyze(d, **o)
                except Exception as e:  # noqa: BLE001
                    bad.append(f"{name}: {e}")
            names = list(self.results)
            self.show_cb["values"] = names
            if names:
                if self.show_var.get() not in names:
                    self.show_var.set(names[0])
                self._display(); self._fill_compare()
                self._set_status("اكتمل التحليل")
            else:
                self._set_status("تعذّر التحليل")
            if bad:
                messagebox.showwarning("ملفات لم تُحلَّل", "\n".join(bad))
        except Exception:  # noqa: BLE001
            messagebox.showerror("خطأ", traceback.format_exc(limit=3))
            self._set_status("تعذّر التحليل")
        finally:
            self.config(cursor="")

    def _display(self):
        r = self.results.get(self.show_var.get())
        if not r:
            return
        self.fig.clear()
        core.make_figure(r, fig=self.fig)
        self.canvas.draw_idle()
        self.tree.delete(*self.tree.get_children())
        for i, (sym, v, u, mean) in enumerate(core.parameter_table(r)):
            meaning = core._MEAN_AR.get(sym, mean)
            self.tree.insert("", "end", tags=["odd"] if i % 2 else [], values=(meaning, u, core.fmt(v), sym))
        d = r["data"]
        lines = [f"{d.name}", f"{d.nx} x {d.ny} px   scan {d.size[0]:.4g} x {d.size[1]:.4g} µm   "
                 f"step {d.dx * 1000:.3g} nm   channel {d.channel}", ""]
        lines += ["• " + s for s in d.notes + r["steps"]]
        if r["warnings"]:
            lines += [""] + ["! " + w for w in r["warnings"]]
        for c in core.comparison_rows(r):
            lines.append(f"published {c['label']}: {c['pub']}  |  tool {c['tool']}  |  {c['diff']}  |  {c['verdict']}")
        self.log.delete("1.0", "end"); self.log.insert("1.0", "\n".join(lines))

    def _fill_compare(self):
        self.cmp.delete(*self.cmp.get_children())
        for i, (n, r) in enumerate(self.results.items()):
            vals = {**r["height"], **r["hybrid"], **r["spatial"],
                    "H": r["psd"]["fit"]["H"] if r["psd"]["fit"]["ok"] else None}
            self.cmp.insert("", "end", tags=["odd"] if i % 2 else [],
                            values=(n,) + tuple(core.fmt(vals[k]) for k in self.cmp_keys))

    # ----------------------------------------------------------------- export
    def _need_result(self):
        if not self.results:
            messagebox.showinfo("لا نتائج", "اضغط «تحليل» أولًا.")
            return False
        return True

    def _stem(self):
        names = list(self.results)
        s = os.path.splitext(names[0])[0] if len(names) == 1 else f"{len(names)}_samples"
        return re.sub(r"[^A-Za-z0-9_-]+", "_", s)[:40]

    def save_pdf(self, lang="ar"):
        if not self._need_result():
            return
        tag = "AR_" if lang == "ar" else ""
        path = filedialog.asksaveasfilename(defaultextension=".pdf", filetypes=[("PDF", "*.pdf")],
                                            initialfile=f"AFM_Report_{tag}{self._stem()}.pdf")
        if not path:
            return
        self.config(cursor="watch"); self._set_status("جارٍ إنشاء التقرير")
        try:
            core.build_pdf_report(path, list(self.results.values()), lang=lang)
            self._set_status("حُفظ التقرير بنجاح")
            if messagebox.askyesno("تم", "حُفظ التقرير. هل تريد فتحه الآن؟"):
                os.startfile(path)
        except Exception:  # noqa: BLE001
            messagebox.showerror("خطأ", traceback.format_exc(limit=3))
        finally:
            self.config(cursor="")

    def save_png(self):
        if not self._need_result():
            return
        stem = re.sub(r"[^A-Za-z0-9_-]+", "_", os.path.splitext(self.show_var.get())[0])[:40]
        path = filedialog.asksaveasfilename(defaultextension=".png", filetypes=[("PNG", "*.png")],
                                            initialfile=f"AFM_{stem}.png")
        if path:
            self.fig.savefig(path, dpi=300, bbox_inches="tight")
            self._set_status("حُفظ الرسم بنجاح")

    def save_csv(self):
        if not self._need_result():
            return
        folder = filedialog.askdirectory(title="اختر مجلد حفظ الجداول")
        if not folder:
            return
        for name, r in self.results.items():
            p = os.path.join(folder, "AFM_" + re.sub(r"[^A-Za-z0-9_-]+", "_", os.path.splitext(name)[0])[:40] + ".csv")
            with open(p, "w", encoding="utf-8-sig", newline="") as f:
                f.write(core.tables_csv(r))
        self._set_status("حُفظت الجداول بنجاح")


def main():
    if sys.platform == "win32":
        try:
            import ctypes
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except Exception:  # noqa: BLE001
            pass
    register_private_fonts()
    app = App()
    if os.environ.get("PHYLAB_SELFTEST"):
        _selftest(app, os.environ["PHYLAB_SELFTEST"], os.environ.get("PHYLAB_SELFTEST_FILES", "").split("|"))
    app.mainloop()


def _selftest(app, out, files):
    """Headless check of the packaged app: load, analyse, export both reports, quit."""
    log = []
    filedialog.askopenfilenames = lambda **k: [f for f in files if f]
    filedialog.asksaveasfilename = lambda **k: os.path.join(out, k.get("initialfile", "x"))
    filedialog.askdirectory = lambda **k: out
    messagebox.askyesno = lambda *a, **k: False
    messagebox.showerror = messagebox.showwarning = lambda t, m, **k: log.append(f"{t}: {m}")

    def run():
        try:
            app.add_files()
            app.listbox.selection_clear(0, "end"); app.listbox.selection_set(0); app._show_source()
            app.source_var.set("selftest source")
            app.analyze(); app.save_pdf("ar"); app.save_pdf("en"); app.save_csv(); app.save_png()
            log.append("fonts: " + ", ".join(sorted(f for f in tkfont.families(app) if "Tosh" in f)))
            for n, r in app.results.items():
                log.append(f"{n}: Sq {core.fmt(r['height']['Sq'])} nm, H {core.fmt(r['psd']['fit']['H'])}, "
                           f"source '{r['data'].source}'")
            log.append("OK")
        except Exception:  # noqa: BLE001
            log.append(traceback.format_exc())
        with open(os.path.join(out, "selftest.log"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(log))
        app.destroy()
    app.after(1500, run)


if __name__ == "__main__":
    main()
