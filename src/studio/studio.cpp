// Foiley Studio: airfoils, polars, aircraft and studies in one window (Dear ImGui, ImPlot, GLFW).
#include "aero/study.hpp"

#include <GLFW/glfw3.h>
#include <imgui.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>
#include <imgui_stdlib.h>
#include <implot.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <functional>
#include <set>
#include <thread>
#include <utility>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
// after windows.h
#include <commdlg.h>
#else
#include <signal.h>
#include <unistd.h>
#endif

using namespace foiley;

namespace {

/// OpenGL functions, fetched once a window exists so that the command line needs no graphics library.
template <class R, class... A>
R gl(const char* name, A... a) {
#ifdef _WIN32
    return reinterpret_cast<R(__stdcall*)(A...)>(glfwGetProcAddress(name))(a...);
#else
    return reinterpret_cast<R (*)(A...)>(glfwGetProcAddress(name))(a...);
#endif
}

/// One calculation in the background; the result is taken over by the window thread.
class Job {
    std::thread worker;
    std::atomic<bool> finished{true};
    std::function<void()> deliver;
    std::string failure;

public:
    Progress progress;
    std::string title;
    ~Job() { stop(); }
    bool busy() const { return worker.joinable(); }
    void stop() {
        progress.cancel();
        if (worker.joinable()) worker.join();
    }
    /// `work` runs in the background and returns what to do with its result in the window thread.
    void start(std::string name, std::function<std::function<void()>(const Progress&)> work) {
        if (busy()) return;
        title = std::move(name), progress = Progress(), failure.clear(), finished = false;
        worker = std::thread([this, work, p = progress] {
            try {
                deliver = work(p);
            } catch (const std::exception& e) {
                failure = e.what();
            }
            finished = true;
            glfwPostEmptyEvent();
        });
    }
    /// Takes a finished result; returns an error message, if any, and appends remarks to `notes`.
    std::string poll(std::string& notes) {
        if (!busy() || !finished) return {};
        worker.join();
        std::string m = failure;
        notes.clear();
        for (auto& w : progress.take_log()) notes += (notes.empty() ? "" : "; ") + w;
        if (m.empty() && deliver) deliver();
        deliver = nullptr;
        return m;
    }
};

std::string file_dialog([[maybe_unused]] bool save, [[maybe_unused]] const char* filter) {
#ifdef _WIN32
    wchar_t path[4096] = L"";
    std::wstring f;
    for (const char* c = filter; *c || c[1]; c++) f += wchar_t(*c);
    f += L'\0';
    OPENFILENAMEW o{};
    o.lStructSize = sizeof o, o.lpstrFilter = f.c_str(), o.lpstrFile = path, o.nMaxFile = 4096;
    o.Flags = OFN_NOCHANGEDIR | (save ? OFN_OVERWRITEPROMPT : OFN_FILEMUSTEXIST);
    if (!(save ? GetSaveFileNameW(&o) : GetOpenFileNameW(&o))) return {};
    auto u = std::filesystem::path(path).u8string();
    return {u.begin(), u.end()};
#else
    // the desktop's own dialog
    FILE* p = popen(save ? "zenity --file-selection --save --confirm-overwrite 2>/dev/null || kdialog --getsavefilename 2>/dev/null" : "zenity --file-selection 2>/dev/null || kdialog --getopenfilename 2>/dev/null", "r");
    std::string r;
    char b[512];
    while (p && std::fgets(b, sizeof b, p)) r += b;
    if (p) pclose(p);
    return trim(r);
#endif
}

/// Copies of unsaved work, one file per running window: the project's path on the first line, then the project.
namespace recovery {
namespace fs = std::filesystem;
fs::path folder() {
#ifdef _WIN32
    const wchar_t* base = _wgetenv(L"LOCALAPPDATA");
    return base ? fs::path(base) / L"Foiley" / L"recovery" : fs::path();
#else
    if (const char* x = std::getenv("XDG_STATE_HOME"); x && *x) return fs::path(x) / "foiley";
    const char* home = std::getenv("HOME");
    return home ? fs::path(home) / ".local/state/foiley" : fs::path();
#endif
}
long self() {
#ifdef _WIN32
    return long(GetCurrentProcessId());
#else
    return long(getpid());
#endif
}
bool running(long id) {
#ifdef _WIN32
    HANDLE h = OpenProcess(SYNCHRONIZE, FALSE, DWORD(id));
    const bool alive = h && WaitForSingleObject(h, 0) == WAIT_TIMEOUT;
    if (h) CloseHandle(h);
    return alive;
#else
    return kill(pid_t(id), 0) == 0;
#endif
}
std::string text(const fs::path& p) {
    auto u = p.u8string();
    return {u.begin(), u.end()};
}
std::string own() { return folder().empty() ? "" : text(folder() / (std::to_string(self()) + ".recovery")); }
/// The newest file left by a window that no longer runs.
std::string left_over() {
    std::error_code e;
    fs::path best;
    for (auto& f : fs::directory_iterator(folder(), e)) {
        if (f.path().extension() != ".recovery") continue;
        const long id = std::strtol(f.path().stem().string().c_str(), nullptr, 10);
        if (id <= 0 || id == self() || running(id)) continue;
        if (best.empty() || fs::last_write_time(f, e) > fs::last_write_time(best, e)) best = f.path();
    }
    return best.empty() ? "" : text(best);
}
void remove(const std::string& file) {
    std::error_code e;
    if (!file.empty()) fs::remove(fs::path(std::u8string(file.begin(), file.end())), e);
}
}  // namespace recovery

struct Studio {
    Project project = Project::starter();
    std::string path, message, notes;
    Job job;
    int tab = 0, select_tab = -1;

    // undo: the project as text after each edit
    std::vector<std::string> history;
    size_t now = 0;
    std::string saved;

    // unsaved work
    std::string found, copied;       // a recovery file of an earlier run; what this run's own file holds
    double copy_time = -1e9;
    std::function<void()> pending;   // waits for the answer to "save the changes?"
    bool closing = false;
    bool dirty() const { return history[now] != saved; }
    /// Does `f` now, or after asking what to do with unsaved changes.
    void guard(std::function<void()> f) {
        track_edits(true);
        if (dirty()) pending = std::move(f);
        else f();
    }
    void copy_unsaved(double time) {
        if (!dirty()) {
            if (!copied.empty()) recovery::remove(recovery::own()), copied.clear();
            return;
        }
        if (history[now] == copied || time - copy_time < 20) return;
        copy_time = time;
        const std::string file = recovery::own();
        if (file.empty()) return;
        try {
            std::filesystem::create_directories(recovery::folder());
            write_file(file, path + "\n" + history[now]), copied = history[now];
        } catch (const std::exception& e) {
            notes = std::string("no recovery copy could be written: ") + e.what();
        }
    }
    void recover() {
        attempt([&] {
            const std::string t = read_file(found);
            const size_t n = t.find('\n');
            if (n == t.npos) throw Error("the recovery file is damaged");
            project = Project::from_json(Json::parse(std::string_view(t).substr(n + 1))), path = t.substr(0, n);
            reset(), saved.clear(), copy_time = -1e9, copy_unsaved(0);
            recovery::remove(found);
        });
        found.clear();
    }

    // airfoils and polars
    std::string foil = "NACA 2412", designation = "NACA 4412";
    std::set<std::string> shown{"NACA 2412"};
    struct Edit {
        double thickness = 12, camber = 2, gap = 0, nose = 1, hinge = 0.75, flap = 0;
    } edit;
    std::string edit_of;
    double re = 5e5, mach = 0, ncrit = 9, xtr[2] = {1, 1}, from = -6, to = 16, step = 0.5;
    std::string re_list = "2e5, 5e5";
    std::vector<Polar> polars;
    double live_alpha = 4;
    std::optional<PointDetail> live;
    std::string live_key;
    double target_cl = 0.5, target_re = 5e5, target_thickness = 10;

    // aircraft and studies
    size_t plane = 0, wing = 0, study = 0;
    std::vector<StudyResult> results;
    std::shared_ptr<SectionTables> tables = std::make_shared<SectionTables>();
    std::string tables_key, view_key;
    std::shared_ptr<AeroModel> view;
    std::optional<Point> view_point;
    float yaw = 35, pitch = 25, zoom = 1;
    double view_alpha = 3;
    bool view_skin = false;
    int point = 0;
    std::string respond;
    Flight flight;
    std::vector<ControlInput> fly_inputs{{"elevator", -2, 1, 0.5}};
    double fly_speed = 0, fly_time = 8;
    std::string show;  // the tab of the results to bring to the front
    int front(const char* tab_) const { return show == tab_ ? int(ImGuiTabItemFlags_SetSelected) : 0; }

    Studio() { reset(); }
    void reset() {
        history = {project.json().dump()}, now = 0, saved = history[0];
        plane = wing = study = 0, polars.clear(), results.clear(), flight = {}, fly_speed = 0, tables = std::make_shared<SectionTables>(), view_key.clear(), live_key.clear();
        foil = project.foils.empty() ? "" : project.foils.begin()->first, shown = {foil};
    }
    template <class F>
    void attempt(F f) {
        try {
            f();
        } catch (const std::exception& e) {
            message = e.what();
        }
    }
    void open(const std::string& file) {
        attempt([&] {
            const std::string low = lower(file);
            const bool own = low.ends_with(".foiley");
            if (own || low.ends_with(".xml") || low.ends_with(".xfl") || low.ends_with(".fl5")) {
                guard([this, file, own] {
                    attempt([&] {
                        project = Project::load(file), path = own ? file : "";
                        reset();
                        for (auto& n : project.notes) message += (message.empty() ? "" : "\n") + n;
                    });
                });
            } else if (low.ends_with(".stl")) {
                if (project.planes.empty()) throw Error("add an aircraft first");
                project.planes[plane].bodies.push_back(Body::from_stl(file, 1));
            } else add(Foil::load(file));
        });
    }
    void add(Foil f) {
        std::string base = f.name.empty() ? "airfoil" : f.name;
        for (int i = 2; project.foils.contains(f.name); i++) f.name = base + fmt(" (%d)", i);
        foil = f.name, shown.insert(foil), project.foils[foil] = std::move(f);
    }
    bool save(bool as) {
        track_edits(true);
        std::string file = path;
        if (as || file.empty()) file = file_dialog(true, "Foiley project\0*.foiley\0\0");
        if (file.empty()) return false;
        if (!lower(file).ends_with(".foiley")) file += ".foiley";
        attempt([&] { project.save(file), path = file, saved = project.json().dump(); });
        return !dirty();
    }
    void track_edits(bool always = false) {
        if (!always && ImGui::IsAnyItemActive()) return;
        std::string t = project.json().dump();
        if (t == history[now]) return;
        history.resize(now + 1), history.push_back(std::move(t));
        if (history.size() > 200) history.erase(history.begin());
        now = history.size() - 1;
    }
    void travel(int d) {
        if ((d < 0 && !now) || (d > 0 && now + 1 >= history.size())) return;
        now += size_t(d);
        attempt([&] { project = Project::from_json(Json::parse(history[now])); });
        plane = std::min(plane, project.planes.empty() ? 0 : project.planes.size() - 1), wing = 0, study = 0;
        if (!project.foils.contains(foil)) foil = project.foils.empty() ? "" : project.foils.begin()->first;
    }

    void frame();
    void menu();
    void airfoils();
    void polar_tab();
    void aircraft();
    void studies();
    void draw_view(ImVec2 size);
    void study_results(const StudyResult& r);
    void flight_tab(const StudyResult& r);
    FlowConditions flow() const {
        FlowConditions c;
        c.re = re, c.mach = mach, c.ncrit = ncrit, c.xtr_top = xtr[0], c.xtr_bot = xtr[1];
        return c;
    }
};

// ---- small widgets ---------------------------------------------------------------------------------------------------

bool number(const char* label, double& v, const char* format = "%.4g", float width = 90) {
    ImGui::SetNextItemWidth(width * ImGui::GetFontSize() / 15);
    double x = v;
    if (!ImGui::InputDouble(label, &x, 0, 0, format, ImGuiInputTextFlags_EnterReturnsTrue) && !ImGui::IsItemDeactivatedAfterEdit()) return false;
    if (!std::isfinite(x)) return false;
    v = x;
    return true;
}
bool text(const char* label, std::string& s, float width = 160) {
    ImGui::SetNextItemWidth(width * ImGui::GetFontSize() / 15);
    return ImGui::InputText(label, &s);
}
template <class List, class Name>
bool choose(const char* label, const std::string& shown, const List& list, Name name, float width = 160) {
    bool changed = false;
    ImGui::SetNextItemWidth(width * ImGui::GetFontSize() / 15);
    if (ImGui::BeginCombo(label, shown.c_str())) {
        int i = 0;
        for (auto& x : list) {
            ImGui::PushID(i++);
            changed |= name(x);
            ImGui::PopID();
        }
        ImGui::EndCombo();
    }
    return changed;
}
void line(const std::string& name, const Vec& x, const Vec& y, bool marks = false) {
    if (x.empty()) return;
    if (marks) ImPlot::SetNextMarkerStyle(ImPlotMarker_Circle, 2.5f);
    ImPlot::PlotLine(name.c_str(), x.data(), y.data(), int(x.size()));
}
bool plot(const char* title, const char* x, const char* y, ImVec2 size, ImPlotFlags flags = 0) {
    if (!ImPlot::BeginPlot(title, size, flags)) return false;
    ImPlot::SetupAxes(x, y, ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
    return true;
}
/// Sizes a grid of plots to the space left.
ImVec2 tile(int columns, int rows) {
    ImVec2 a = ImGui::GetContentRegionAvail(), s = ImGui::GetStyle().ItemSpacing;
    return {(a.x - s.x * float(columns - 1)) / float(columns), std::max((a.y - s.y * float(rows - 1)) / float(rows), 180.f)};
}

// ---- airfoils --------------------------------------------------------------------------------------------------------

void Studio::airfoils() {
    ImGui::BeginChild("list", {ImGui::GetFontSize() * 19, 0}, ImGuiChildFlags_Borders);
    ImGui::SeparatorText("Add");
    text("##naca", designation);
    ImGui::SameLine();
    if (ImGui::Button("NACA")) attempt([&] { add(Foil::naca(designation)); });
    ImGui::SetItemTooltip("4-, 5-digit, modified, 16-, 6- and 6A-series,\nfor example 23012, 0012-64, 64(2)-415 a=0.5");
    ImGui::SameLine();
    if (ImGui::Button("File"))
        if (auto f = file_dialog(false, "Airfoil coordinates\0*.dat;*.txt\0All files\0*.*\0\0"); !f.empty()) open(f);
    ImGui::SeparatorText("Airfoils");
    std::string gone;
    for (auto& [n, f] : project.foils) {
        ImGui::PushID(n.c_str());
        bool on = shown.contains(n);
        if (ImGui::Checkbox("##on", &on)) on ? void(shown.insert(n)) : void(shown.erase(n));
        ImGui::SameLine();
        if (ImGui::Selectable(n.c_str(), n == foil)) foil = n, shown.insert(n);
        if (ImGui::BeginPopupContextItem()) {
            if (ImGui::MenuItem("Duplicate")) gone = "+" + n;
            if (ImGui::MenuItem("Save coordinates"))
                if (auto p = file_dialog(true, "Airfoil coordinates\0*.dat\0\0"); !p.empty()) attempt([&] { write_file(p, f.dat()); });
            if (ImGui::MenuItem("Delete")) gone = "-" + n;
            ImGui::EndPopup();
        }
        ImGui::PopID();
    }
    if (!gone.empty()) attempt([&] {
        const std::string n = gone.substr(1);
        if (gone[0] == '+') return add(project.foils.at(n));
        for (auto& p : project.planes)
            for (auto& w : p.wings)
                for (size_t i = 0; i < w.sections.size(); i++)
                    if (w.foil(i, true) == n || w.foil(i, false) == n) throw Error("'" + n + "' is used by wing '" + w.name + "' of " + p.name);
        project.foils.erase(n), shown.erase(n);
        foil = project.foils.empty() ? "" : project.foils.begin()->first;
    });
    if (project.foils.contains(foil)) {
        const Foil& f = project.foils.at(foil);
        const auto p = f.props();
        auto percent = [](double v) { return std::round(1e5 * v) / 1e3; };
        if (edit_of != foil) edit_of = foil, edit = {percent(p.thickness), percent(p.camber), percent(p.te_gap), 1, 0.75, 0};
        ImGui::SeparatorText("Change into a new airfoil");
        number("thickness %", edit.thickness), number("camber %", edit.camber), number("trailing-edge gap %", edit.gap), number("nose radius factor", edit.nose);
        number("flap hinge x/c", edit.hinge), number("flap angle", edit.flap);
        if (ImGui::Button("Create")) attempt([&] {
            Foil g = f;
            if (edit.thickness != percent(p.thickness) || edit.camber != percent(p.camber))
                g = g.scaled(edit.thickness / 100 / p.thickness, std::abs(p.camber) > 1e-6 ? edit.camber / 100 / p.camber : 1);
            if (std::abs(edit.nose - 1) > 1e-6) g = g.with_nose_radius(edit.nose);
            if (edit.gap != percent(p.te_gap)) g = g.with_te_gap(edit.gap / 100);
            if (edit.flap != 0) g = g.flapped(edit.hinge, 0.5, edit.flap);
            g.name = foil + " mod";
            add(g);
        });
        ImGui::SeparatorText("Optimise for least drag");
        number("at CL", target_cl), number("at Reynolds number", target_re), number("min thickness %", target_thickness);
        ImGui::BeginDisabled(job.busy());
        if (ImGui::Button("Optimise")) {
            OptimiseSettings o;
            o.points = {{target_cl, target_re, 1, false}}, o.flow = flow(), o.min_thickness = target_thickness / 100;
            job.start("Optimising " + foil, [this, f, o](const Progress& g) -> std::function<void()> {
                auto r = optimise(f, o, g);
                return [this, r] { add(r.foil), notes = fmt("drag %.1f %% of the start after %d polars", 100 * r.score / r.initial, r.evaluations); };
            });
        }
        ImGui::EndDisabled();
    }
    ImGui::EndChild();
    ImGui::SameLine();
    ImGui::BeginChild("plots");
    if (ImPlot::BeginPlot("##shape", {-1, ImGui::GetContentRegionAvail().y * 0.55f}, ImPlotFlags_Equal)) {
        ImPlot::SetupAxes("x/c", "y/c");
        for (auto& n : shown)
            if (auto f = project.foils.find(n); f != project.foils.end()) line(n, f->second.x, f->second.y);
        ImPlot::EndPlot();
    }
    if (ImGui::BeginTable("props", 9, ImGuiTableFlags_RowBg | ImGuiTableFlags_Borders | ImGuiTableFlags_SizingStretchProp)) {
        for (auto h : {"airfoil", "thickness", "at", "camber", "at", "nose radius", "TE gap", "TE angle", "area"}) ImGui::TableSetupColumn(h);
        ImGui::TableHeadersRow();
        for (auto& n : shown) {
            auto f = project.foils.find(n);
            if (f == project.foils.end()) continue;
            auto p = f->second.props();
            ImGui::TableNextColumn(), ImGui::TextUnformatted(n.c_str());
            for (auto [v, d] : {std::pair{100 * p.thickness, "%.2f %%"}, {p.x_thickness, "%.3f"}, {100 * std::max(p.camber, 0.0) + 100 * std::min(p.camber, 0.0) * (p.camber < -5e-5), "%.2f %%"}, {p.x_camber, "%.3f"}, {100 * p.le_radius, "%.2f %%"}, {100 * p.te_gap, "%.2f %%"}, {p.te_angle, "%.1f deg"}, {p.area, "%.4f"}})
                ImGui::TableNextColumn(), ImGui::Text(d, v);
        }
        ImGui::EndTable();
    }
    ImGui::EndChild();
}

// ---- polars ----------------------------------------------------------------------------------------------------------

void Studio::polar_tab() {
    ImGui::BeginChild("settings", {ImGui::GetFontSize() * 19, 0}, ImGuiChildFlags_Borders);
    ImGui::SeparatorText("Flow");
    number("Mach", mach), number("Ncrit", ncrit);
    ImGui::SetItemTooltip("9 smooth air, 11-13 sailplanes, 4-5 turbulent tunnels");
    number("trip, upper x/c", xtr[0]), number("trip, lower x/c", xtr[1]);
    ImGui::SeparatorText("Polars of the ticked airfoils");
    text("Reynolds numbers", re_list, 110);
    number("from", from, "%.3g", 50), ImGui::SameLine(), number("to", to, "%.3g", 50), ImGui::SameLine(), number("step", step, "%.3g", 50);
    for (auto& [n, f] : project.foils) {
        bool on = shown.contains(n);
        if (ImGui::Checkbox(n.c_str(), &on)) on ? void(shown.insert(n)) : void(shown.erase(n));
    }
    ImGui::BeginDisabled(job.busy());
    if (ImGui::Button("Run")) attempt([&] {
        std::vector<std::pair<Foil, PolarSettings>> work;
        for (auto& r : split(re_list, ", ;"))
            for (auto& n : shown)
                if (auto f = project.foils.find(n); f != project.foils.end()) {
                    PolarSettings s;
                    s.flow = flow(), s.flow.re = std::strtod(r.c_str(), nullptr), s.values = range(from, to, step);
                    work.emplace_back(f->second, s);
                }
        job.start("Polars", [this, work](const Progress& g) -> std::function<void()> {
            auto out = std::make_shared<std::vector<Polar>>(work.size());
            std::atomic<size_t> done{0};
            parallel_for(work.size(), [&](size_t i) {
                (*out)[i] = run_polar(work[i].first, work[i].second, g);
                g.set(double(++done) / double(work.size()));
            });
            return [this, out] {
                for (auto& p : *out) {
                    std::erase_if(polars, [&](auto& q) { return q.foil == p.foil && q.settings.label() == p.settings.label(); });
                    polars.push_back(std::move(p));
                }
            };
        });
    });
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Clear")) polars.clear();
    ImGui::SameLine();
    if (ImGui::Button("Export"))
        if (auto f = file_dialog(true, "Table\0*.csv\0XFOIL polar\0*.pol\0\0"); !f.empty() && !polars.empty()) attempt([&] {
            const size_t dot = f.find_last_of('.');
            const std::string stem = f.substr(0, dot), ext = dot == f.npos ? ".csv" : f.substr(dot);
            for (size_t i = 0; i < polars.size(); i++) write_file(polars.size() == 1 ? stem + ext : stem + fmt("_%d", int(i + 1)) + ext, ext == ".pol" ? polars[i].xfoil_text() : polars[i].csv());
        });
    ImGui::SeparatorText("Live point");
    if (choose("airfoil", foil, project.foils, [&](auto& x) { return ImGui::Selectable(x.first.c_str(), x.first == foil) && (foil = x.first, true); }, 120)) live_key.clear();
    number("Reynolds number", re, "%.4g");
    static const double lo = -12, hi = 20;
    ImGui::SetNextItemWidth(-ImGui::GetFontSize() * 4);
    ImGui::SliderScalar("alpha", ImGuiDataType_Double, &live_alpha, &lo, &hi, "%.2f");
    if (project.foils.contains(foil)) {
        std::string key = foil + fmt("|%g %g %g %g %g %g|%d", live_alpha, re, mach, ncrit, xtr[0], xtr[1], int(now));
        if (key != live_key && !job.busy()) attempt([&] {
            live_key = key;
            PolarSettings s;
            s.flow = flow();
            live = run_point(project.foils.at(foil), s, live_alpha, true);
        });
        if (live) {
            auto& p = live->point;
            ImGui::Text("CL %.4f   CD %.5f   Cm %.4f\nL/D %.1f   transition %.2f / %.2f", p.cl, p.cd, p.cm, p.cl / p.cd, p.xtr_top, p.xtr_bot);
        } else ImGui::TextUnformatted("not converged");
    }
    ImGui::EndChild();
    ImGui::SameLine();
    ImGui::BeginChild("plots");
    ImVec2 s = tile(3, 2);
    struct Axis {
        const char *title, *x, *y;
        double (*fx)(const Polar::Point&), (*fy)(const Polar::Point&);
    };
    static const Axis axes[] = {
        {"Lift", "alpha", "CL", [](const Polar::Point& p) { return p.alpha; }, [](const Polar::Point& p) { return p.cl; }},
        {"Drag polar", "CD", "CL", [](const Polar::Point& p) { return p.cd; }, [](const Polar::Point& p) { return p.cl; }},
        {"Glide ratio", "CL", "CL/CD", [](const Polar::Point& p) { return p.cl; }, [](const Polar::Point& p) { return p.cl / p.cd; }},
        {"Moment", "alpha", "Cm", [](const Polar::Point& p) { return p.alpha; }, [](const Polar::Point& p) { return p.cm; }},
        {"Transition, upper side", "x/c", "CL", [](const Polar::Point& p) { return p.xtr_top; }, [](const Polar::Point& p) { return p.cl; }},
    };
    for (int i = 0; i < 5; i++) {
        if (i % 3) ImGui::SameLine();
        if (!plot(axes[i].title, axes[i].x, axes[i].y, s, i ? ImPlotFlags_NoLegend : 0)) continue;
        for (auto& p : polars) {
            Vec x, y;
            for (auto& q : p.points) x.push_back(axes[i].fx(q)), y.push_back(axes[i].fy(q));
            line(p.foil + fmt("  Re %.3g", p.settings.flow.re), x, y);
        }
        ImPlot::EndPlot();
    }
    ImGui::SameLine();
    if (ImPlot::BeginPlot("Pressure at the live point", s, ImPlotFlags_NoLegend)) {
        ImPlot::SetupAxes("x/c", "Cp", ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit | ImPlotAxisFlags_Invert);
        if (live) {
            line("viscous", live->x, live->cp), line("inviscid", live->x, live->cp_inviscid);
            Vec y;
            for (double v : live->y) y.push_back(0.5 - 2 * v);
            line("section", live->x, y);
        }
        ImPlot::EndPlot();
    }
    ImGui::EndChild();
}

// ---- aircraft --------------------------------------------------------------------------------------------------------

ImU32 heat(double t) {
    static const double c[5][3] = {{49, 54, 149}, {90, 160, 205}, {235, 235, 215}, {240, 140, 75}, {165, 15, 38}};
    t = std::clamp(t, 0.0, 1.0) * 4;
    int i = std::min(int(t), 3);
    double f = t - i;
    auto m = [&](int k) { return int(c[i][k] + f * (c[i + 1][k] - c[i][k])); };
    return IM_COL32(m(0), m(1), m(2), 255);
}

void Studio::draw_view(ImVec2 size) {
    ImVec2 at = ImGui::GetCursorScreenPos();
    ImGui::InvisibleButton("view", size);
    ImGuiIO& io = ImGui::GetIO();
    if (ImGui::IsItemActive()) yaw -= io.MouseDelta.x * 0.4f, pitch = std::clamp(pitch + io.MouseDelta.y * 0.4f, -90.f, 90.f);
    if (ImGui::IsItemHovered() && io.MouseWheel != 0) zoom = std::clamp(zoom * std::pow(1.15f, io.MouseWheel), 0.2f, 20.f);
    ImDrawList* d = ImGui::GetWindowDrawList();
    d->PushClipRect(at, {at.x + size.x, at.y + size.y}, true);
    d->AddRectFilled(at, {at.x + size.x, at.y + size.y}, IM_COL32(24, 28, 34, 255));
    if (view) {
        struct Face {
            Vec3 p[4];
            ImU32 color;
            double depth;
        };
        std::vector<Face> faces;
        const int nc = view->settings().chordwise;
        float peak = 0.2f;
        const bool skin = !view->skin().empty() && view_point;
        if (view_point && !skin)
            for (size_t k = 0; k < view->strip_count(); k++)
                for (int i = 1; i < nc; i++) peak = std::max(peak, std::abs(view_point->dcp[k * size_t(nc) + size_t(i)]));
        Vec3 lo{1e9, 1e9, 1e9}, hi{-1e9, -1e9, -1e9};
        auto add = [&](std::array<Vec3, 4> q, ImU32 c) {
            faces.push_back({{q[0], q[1], q[2], q[3]}, c, 0});
            for (Vec3 p : q)
                for (int k = 0; k < 3; k++) lo[k] = std::min(lo[k], p[k]), hi[k] = std::max(hi[k], p[k]);
        };
        if (skin) {
            std::vector<float> sorted;  // the scale leaves out the few highest suctions
            for (float c : view_point->cp) sorted.push_back(-c);
            std::ranges::sort(sorted);
            peak = std::max(0.3f, sorted[sorted.size() * 99 / 100]);
            for (size_t i = 0; i < view->skin().size(); i++)
                if (const auto& p = view->skin()[i]; !p.hidden) add(p.corner, heat(0.5 - 0.5 * view_point->cp[i] / (view_point->cp[i] > 0 ? 1 : peak)));
        }
        for (size_t k = 0; k < view->strip_count() && !skin; k++)
            for (int i = 0; i < nc; i++) add(view->panel(k, i), view_point ? heat(0.5 + 0.5 * view_point->dcp[k * size_t(nc) + size_t(i)] / peak) : IM_COL32(140, 170, 200, 255));
        for (const Body& b : view->plane().bodies)
            for (int i = 0; i < 24 && !skin; i++)
                for (int k = 0; k < 16; k++) {
                    double x0 = b.frames[0].x + b.length() * i / 24, x1 = b.frames[0].x + b.length() * (i + 1) / 24, a0 = 2 * pi * k / 16, a1 = 2 * pi * (k + 1) / 16;
                    int g = int(120 + 70 * std::cos(a0));
                    add({b.surface(x0, a0), b.surface(x0, a1), b.surface(x1, a1), b.surface(x1, a0)}, IM_COL32(g, g, g + 10, 255));
                }
        const Vec3 mid = (lo + hi) * 0.5;
        const double scale = zoom * 0.9 * std::min(size.x, size.y * 1.6f) / std::max((hi - lo).norm(), 1e-6);
        const double cy = std::cos(yaw * rad), sy = std::sin(yaw * rad), cp = std::cos(pitch * rad), sp = std::sin(pitch * rad);
        auto project_ = [&](Vec3 p, double& depth) {
            p = p - mid;
            double u = p.y * cy + p.x * sy, v = -p.y * sy + p.x * cy;
            depth = -v * cp - p.z * sp;
            return ImVec2(at.x + size.x / 2 + float(u * scale), at.y + size.y / 2 + float((v * sp - p.z * cp) * scale));
        };
        for (Face& f : faces) {
            f.depth = 0;
            for (Vec3 p : f.p) {
                double z;
                project_(p, z), f.depth += z;
            }
        }
        std::sort(faces.begin(), faces.end(), [](auto& a, auto& b) { return a.depth > b.depth; });
        for (Face& f : faces) {
            double z;
            ImVec2 q[4] = {project_(f.p[0], z), project_(f.p[1], z), project_(f.p[2], z), project_(f.p[3], z)};
            d->AddQuadFilled(q[0], q[1], q[2], q[3], f.color);
            d->AddQuad(q[0], q[1], q[2], q[3], IM_COL32(0, 0, 0, 60));
        }
        double z;
        ImVec2 g = project_(view->inertia().cog, z);
        d->AddCircle(g, 6, IM_COL32(255, 210, 60, 255), 0, 2), d->AddLine({g.x - 6, g.y}, {g.x + 6, g.y}, IM_COL32(255, 210, 60, 255)), d->AddLine({g.x, g.y - 6}, {g.x, g.y + 6}, IM_COL32(255, 210, 60, 255));
        if (view_point) d->AddText({at.x + 10, at.y + 8}, IM_COL32(210, 215, 225, 255), (skin ? fmt("pressure coefficient, %.2f (red) to 1 (blue)      circle: centre of gravity", -peak) : fmt("pressure difference, -%.2f to %.2f      circle: centre of gravity", peak, peak)).c_str());
    }
    d->PopClipRect();
}

/// A table of editable numbers; returns the row to delete, or -1.
template <class Row, class Cells>
int rows(const char* id, std::vector<Row>& list, std::initializer_list<const char*> heads, Cells cells) {
    int gone = -1;
    if (!ImGui::BeginTable(id, int(heads.size()) + 1, ImGuiTableFlags_RowBg | ImGuiTableFlags_SizingStretchSame)) return gone;
    for (auto h : heads) ImGui::TableSetupColumn(h);
    ImGui::TableSetupColumn("##x", ImGuiTableColumnFlags_WidthFixed, ImGui::GetFontSize() * 1.6f);
    ImGui::TableHeadersRow();
    for (size_t i = 0; i < list.size(); i++) {
        ImGui::PushID(int(i));
        cells(list[i]);
        ImGui::TableNextColumn();
        if (ImGui::SmallButton("x")) gone = int(i);
        ImGui::PopID();
    }
    ImGui::EndTable();
    return gone;
}
void cell(const char* id, double& v, const char* format = "%.4g") {
    ImGui::TableNextColumn();
    number(id, v, format, 1000);
}
void vector(const char* label, Vec3& v) {
    ImGui::PushID(label);
    number("##x", v.x, "%.4g", 62), ImGui::SameLine(), number("##y", v.y, "%.4g", 62), ImGui::SameLine(), number("##z", v.z, "%.4g", 62), ImGui::SameLine(), ImGui::TextUnformatted(label);
    ImGui::PopID();
}
void mass_table(const char* id, std::vector<PointMass>& m) {
    int g = rows(id, m, {"item", "kg", "x m", "y m", "z m"}, [](PointMass& p) {
        ImGui::TableNextColumn(), text("##tag", p.tag, 1000);
        cell("##m", p.mass), cell("##x", p.position.x), cell("##y", p.position.y), cell("##z", p.position.z);
    });
    if (g >= 0) m.erase(m.begin() + g);
    if (ImGui::SmallButton("Add mass")) m.push_back({"item", 0.1, {}});
}

void Studio::aircraft() {
    ImGui::BeginChild("tree", {ImGui::GetFontSize() * 34, 0}, ImGuiChildFlags_Borders);
    if (choose("aircraft", project.planes.empty() ? "" : project.planes[plane].name, project.planes, [&](auto& p) { return ImGui::Selectable(p.name.c_str()) && (plane = size_t(&p - project.planes.data()), wing = 0, true); })) view_key.clear();
    ImGui::SameLine();
    if (ImGui::Button("New")) {
        for (auto n : {"NACA 2412", "NACA 0009"}) project.foils.try_emplace(n, Foil::naca(n));
        project.planes.push_back(Plane::glider("NACA 2412", "NACA 0009")), plane = project.planes.size() - 1;
        project.planes.back().name = fmt("Plane %d", int(plane + 1));
    }
    if (project.planes.empty()) return ImGui::EndChild();
    ImGui::SameLine();
    if (ImGui::Button("Copy")) project.planes.push_back(project.planes[plane]), project.planes.back().name += " copy", plane = project.planes.size() - 1;
    ImGui::SameLine();
    if (ImGui::Button("Delete")) {
        project.planes.erase(project.planes.begin() + long(plane)), plane = 0;
        if (project.planes.empty()) return ImGui::EndChild();
    }
    Plane& p = project.planes[plane];
    std::string name = p.name;
    if (text("name", name)) {
        for (auto& s : project.studies)
            if (s.plane == p.name) s.plane = name;
        p.name = name;
    }
    wing = std::min(wing, p.wings.empty() ? 0 : p.wings.size() - 1);
    ImGui::SeparatorText("Wings and tails");
    for (size_t i = 0; i < p.wings.size(); i++) {
        if (i) ImGui::SameLine();
        ImGui::PushID(int(i));
        if (ImGui::RadioButton(p.wings[i].name.c_str(), wing == i)) wing = i;
        ImGui::PopID();
    }
    if (ImGui::SmallButton("Add wing")) {
        Wing w;
        w.kind = WingKind::Other;
        std::string f = project.foils.empty() ? "" : project.foils.begin()->first;
        w.sections = {{0, 0.2, 0, 0, 0, f, ""}, {0.5, 0.15, 0.02, 0, 0, f, ""}}, w.position = {0.5, 0, 0};
        p.wings.push_back(w), wing = p.wings.size() - 1;
    }
    if (!p.wings.empty()) {
        ImGui::SameLine();
        if (ImGui::SmallButton("Remove wing") && p.wings.size() > 1) p.wings.erase(p.wings.begin() + long(wing)), wing = 0;
        Wing& w = p.wings[wing];
        ImGui::PushID(int(wing));
        text("##wname", w.name), ImGui::SameLine();
        static const char* kinds[] = {"main wing", "elevator", "fin", "other"};
        int kind = int(w.kind);
        ImGui::SetNextItemWidth(ImGui::GetFontSize() * 8);
        if (ImGui::Combo("##kind", &kind, kinds, 4)) w.kind = WingKind(kind);
        ImGui::SameLine(), ImGui::Checkbox("both sides", &w.two_sided);
        vector("position m", w.position);
        number("incidence", w.ry, "%.3g", 50), ImGui::SameLine(), number("roll", w.rx, "%.3g", 50), ImGui::SameLine(), number("yaw", w.rz, "%.3g", 50), ImGui::SameLine(), number("mass kg", w.mass, "%.4g", 60);
        int g = rows("sections", w.sections, {"y m", "chord m", "offset m", "dihedral", "twist", "airfoil"}, [&](Section& s) {
            cell("##y", s.y), cell("##c", s.chord), cell("##o", s.offset), cell("##d", s.dihedral), cell("##t", s.twist);
            ImGui::TableNextColumn();
            choose("##f", s.foil, project.foils, [&](auto& f) { return ImGui::Selectable(f.first.c_str()) && (s.foil = f.first, s.foil_left.clear(), true); }, 1000);
        });
        if (g >= 0 && w.sections.size() > 2) w.sections.erase(w.sections.begin() + g);
        if (ImGui::SmallButton("Add section")) {
            Section s = w.sections.back();
            s.y += 0.5 * (s.y - w.sections.front().y), w.sections.push_back(s);
        }
        ImGui::TextUnformatted("Control surfaces");
        g = rows("flaps", w.flaps, {"control", "type", "from m", "to m", "hinge x/c", "gain", "opposite"}, [](Flap& f) {
            ImGui::TableNextColumn(), text("##c", f.control, 1000);
            ImGui::TableNextColumn(), ImGui::SetNextItemWidth(-1);
            if (int k = int(f.kind); ImGui::Combo("##k", &k, "plain\0split\0slotted\0Fowler\0")) f.kind = FlapKind(k);
            cell("##a", f.from), cell("##b", f.to), cell("##h", f.hinge), cell("##g", f.gain);
            ImGui::TableNextColumn(), ImGui::Checkbox("##d", &f.differential);
        });
        ImGui::SetItemTooltip("hinge 0 turns the whole surface; opposite: ailerons");
        if (g >= 0) w.flaps.erase(w.flaps.begin() + g);
        if (ImGui::SmallButton("Add control surface")) w.flaps.push_back({"flap", w.sections.front().y, w.sections.back().y, 0.75, 1, false});
        if (ImGui::TreeNode("Stiffness")) {
            ImGui::TextDisabled("Of the wing at each section, in N m2; 0 in all of them: rigid. Studies then find the loaded shape.");
            if (ImGui::BeginTable("stiff", 3, ImGuiTableFlags_RowBg | ImGuiTableFlags_SizingStretchSame)) {
                for (auto h : {"y m", "bending EI", "torsion GJ"}) ImGui::TableSetupColumn(h);
                ImGui::TableHeadersRow();
                for (size_t i = 0; i < w.sections.size(); i++) {
                    ImGui::PushID(int(i));
                    ImGui::TableNextColumn(), ImGui::Text("%.4g", w.sections[i].y);
                    cell("##ei", w.sections[i].ei), cell("##gj", w.sections[i].gj);
                    ImGui::PopID();
                }
                ImGui::EndTable();
            }
            number("elastic axis, share of the chord", w.elastic_axis, "%.3g", 50);
            ImGui::TreePop();
        }
        ImGui::PopID();
    }
    ImGui::SeparatorText("Bodies");
    int gone = -1;
    for (size_t i = 0; i < p.bodies.size(); i++) {
        ImGui::PushID(int(i) + 1000);
        Body& b = p.bodies[i];
        if (ImGui::TreeNode(b.name.c_str(), "%s, %.3f m", b.name.c_str(), b.length())) {
            vector("position m", b.position);
            number("mass kg", b.mass, "%.4g", 60), ImGui::SameLine(), number("shape exponent", b.exponent, "%.3g", 50);
            int g = rows("frames", b.frames, {"x m", "z m", "half width", "half height"}, [](BodyFrame& f) { cell("##x", f.x), cell("##z", f.z), cell("##w", f.half_width), cell("##h", f.half_height); });
            if (g >= 0 && b.frames.size() > 2) b.frames.erase(b.frames.begin() + g);
            if (ImGui::SmallButton("Add frame")) b.frames.push_back(b.frames.back()), b.frames.back().x += 0.1;
            ImGui::SameLine();
            if (ImGui::SmallButton("Remove body")) gone = int(i);
            ImGui::TreePop();
        }
        ImGui::PopID();
    }
    if (gone >= 0) p.bodies.erase(p.bodies.begin() + gone);
    if (ImGui::SmallButton("Add fuselage")) {
        Body b;
        b.position = {-0.3, 0, 0};
        for (double x : distribution(Spacing::Cosine, 12)) {
            double r = 0.055 * std::sqrt(std::max(0.0, 4 * x * (1 - x))) * (1 - 0.6 * x);
            b.frames.push_back({1.4 * x, 0, r, 1.2 * r});
        }
        p.bodies.push_back(b);
    }
    ImGui::SameLine();
    if (ImGui::SmallButton("From STL"))
        if (auto f = file_dialog(false, "STL surface\0*.stl\0\0"); !f.empty()) open(f);
    ImGui::SeparatorText("Propellers");
    int g = rows("props", p.propellers, {"x m", "y m", "z m", "diameter", "thrust N", "rpm", "up deg", "right deg"}, [](Propeller& q) {
        cell("##x", q.position.x), cell("##y", q.position.y), cell("##z", q.position.z);
        if (q.rotor) ImGui::TableNextColumn(), ImGui::Text("%.4g", q.diameter), ImGui::TableNextColumn(), ImGui::TextUnformatted("of blades");
        else cell("##d", q.diameter), cell("##t", q.thrust);
        cell("##r", q.rpm), cell("##u", q.pitch), cell("##s", q.yaw);
    });
    ImGui::SetItemTooltip("up and right: tilt of the thrust line. Blades of 'foiley prop design' make the thrust follow the speed and the rpm");
    if (g >= 0) p.propellers.erase(p.propellers.begin() + g);
    for (size_t i = 0; i < p.propellers.size(); i++) {
        Propeller& q = p.propellers[i];
        ImGui::PushID(int(i) + 2000);
        if (q.rotor) {
            ImGui::Text("%d: %s, %d blades", int(i + 1), q.rotor->name.c_str(), q.rotor->blades), ImGui::SameLine();
            if (ImGui::SmallButton("Remove blades")) q.rotor.reset();
        } else if (ImGui::SmallButton(fmt("Blades of propeller %d from a file", int(i + 1)).c_str()))
            if (auto f = file_dialog(false, "Propeller\0*.json\0\0"); !f.empty()) attempt([&] {
                Rotor r = Rotor::from_json(Json::parse(read_file(f)));
                for (auto& s : r.stations)
                    if (!project.foils.contains(s.foil)) project.foils[s.foil] = Foil::find(s.foil);
                q.diameter = r.diameter, q.rpm = q.rpm > 0 ? q.rpm : 8000, q.rotor = std::move(r);
            });
        ImGui::PopID();
    }
    if (ImGui::SmallButton("Add propeller")) p.propellers.push_back({"Propeller", {-0.3, 0, 0}, 0.25, 2, 6000, 0.75, true, 0, 0, {}});
    ImGui::SeparatorText("Masses");
    mass_table("masses", p.point_masses);
    ImGui::EndChild();
    ImGui::SameLine();

    ImGui::BeginChild("view3d");
    static const double lo = -10, hi = 15;
    ImGui::SetNextItemWidth(ImGui::GetFontSize() * 16);
    ImGui::SliderScalar("alpha of the picture (inviscid)", ImGuiDataType_Double, &view_alpha, &lo, &hi, "%.1f deg");
    ImGui::SameLine(), ImGui::Checkbox("pressures on the surface", &view_skin);
    if (!ImGui::IsAnyItemActive() || view_key.empty() || ImGui::IsItemActive()) {
        const std::string key = p.json().dump() + fmt("%g %d", view_alpha, view_skin);
        if (key != view_key) {
            view_key = key;
            try {
                AeroSettings s;
                s.viscous = false, s.surface = view_skin, s.strips = 16, s.chordwise = 6;
                view = std::make_shared<AeroModel>(p, project.foils, s);
                State t;
                t.alpha = view_alpha;
                view_point = view->solve(t);
            } catch (const std::exception& e) {
                view.reset(), view_point.reset(), message = e.what();
            }
        }
    }
    if (view) {
        const Inertia& in = view->inertia();
        ImGui::Text("area %.4f m2   span %.3f m   mean chord %.4f m   mass %.3f kg   CoG %.4f, %.4f, %.4f m", view->area, view->span, view->mac, in.mass, in.cog.x, in.cog.y, in.cog.z);
        if (view_point) ImGui::Text("CL %.4f   CDi %.5f   Cm %.4f   span efficiency %.3f", view_point->cl, view_point->cdi, view_point->cm, view_point->efficiency);
    }
    draw_view(ImGui::GetContentRegionAvail());
    ImGui::EndChild();
}

// ---- studies ---------------------------------------------------------------------------------------------------------

void Studio::flight_tab(const StudyResult& r) {
    ImGui::TextDisabled("Flies the aircraft of this study from level flight at one speed, with all its section polars.");
    std::vector<std::string> controls;
    for (auto& p : project.planes)
        if (p.name == r.study.plane) controls = p.controls();
    controls.push_back("throttle");
    if (fly_speed <= 0) fly_speed = r.points[size_t(point)].state.speed;
    number("speed m/s", fly_speed, "%.4g", 60), ImGui::SameLine(), number("duration s", fly_time, "%.4g", 60);
    const int g = rows("inputs", fly_inputs, {"control", "deg", "at s", "for s"}, [&](ControlInput& c) {
        ImGui::TableNextColumn(), choose("##c", c.control, controls, [&](auto& n) { return ImGui::Selectable(n.c_str()) && (c.control = n, true); }, 1000);
        cell("##a", c.amount), cell("##s", c.start), cell("##h", c.hold);
    });
    ImGui::SetItemTooltip("added to the trimmed setting; for 0 s: it stays. The throttle counts as a share, not in degrees");
    if (g >= 0) fly_inputs.erase(fly_inputs.begin() + g);
    if (ImGui::SmallButton("Add input")) fly_inputs.push_back({controls.front(), -2, 1, 0.5});
    ImGui::SameLine();
    ImGui::BeginDisabled(job.busy());
    if (ImGui::Button("Fly")) attempt([&] {
        Study s = r.study;
        s.vary = Vary::Speed, s.values = {fly_speed}, s.level = true;
        const Plane& pl = project.plane(s.plane);
        s.power = !pl.propellers.empty();
        if (s.trim.empty() && std::ranges::find(controls, "elevator") != controls.end()) s.trim = "elevator";
        job.start("Flight", [this, pl, f = project.foils, s, in = fly_inputs, t = fly_time](const Progress& g) -> std::function<void()> {
            auto w = std::make_shared<Flight>(run_flight(pl, f, s, in, t, g));
            return [this, w] { flight = std::move(*w); };
        });
    });
    ImGui::EndDisabled();
    if (flight.path.empty()) return;
    ImGui::SameLine();
    if (ImGui::Button("Export path"))
        if (auto f = file_dialog(true, "Table\0*.csv\0\0"); !f.empty()) attempt([&] { write_file(f, flight.csv()); });
    if (!flight.note.empty()) ImGui::TextWrapped("%s", flight.note.c_str());
    using M = Flight::Moment;
    struct Curve {
        const char* name;
        double (*f)(const M&);
    };
    static const std::pair<const char*, std::vector<Curve>> plots[] = {
        {"Attitude, deg", {{"pitch", [](const M& m) { return m.pitch; }}, {"bank", [](const M& m) { return m.bank; }}, {"heading", [](const M& m) { return m.heading; }}}},
        {"Flow angles, deg", {{"alpha", [](const M& m) { return m.state.alpha; }}, {"beta", [](const M& m) { return m.state.beta; }}}},
        {"Speed, m/s, and load factor", {{"speed", [](const M& m) { return m.state.speed; }}, {"load factor", [](const M& m) { return m.load_factor; }}}},
        {"Height and way to the east, m", {{"height", [](const M& m) { return -m.position.z; }}, {"east", [](const M& m) { return m.position.y; }}}}};
    ImVec2 size = tile(2, 2);
    for (int i = 0; i < 4; i++) {
        if (i % 2) ImGui::SameLine();
        if (!plot(plots[i].first, "s", "", size)) continue;
        for (auto& c : plots[i].second) {
            Vec x, y;
            for (auto& m : flight.path) x.push_back(m.t), y.push_back(c.f(m));
            line(c.name, x, y);
        }
        ImPlot::EndPlot();
    }
}

void Studio::study_results(const StudyResult& r) {
    if (r.points.empty()) return ImGui::TextUnformatted("no point could be solved");
    point = std::clamp(point, 0, int(r.points.size()) - 1);
    if (ImGui::BeginTabBar("views")) {
        if (ImGui::BeginTabItem("Curves")) {
            struct Axis {
                const char *title, *x, *y;
                double (*fx)(const StudyPoint&), (*fy)(const StudyPoint&);
            };
            static const Axis axes[] = {
                {"Lift", "alpha", "CL", [](const StudyPoint& p) { return p.state.alpha; }, [](const StudyPoint& p) { return p.cl; }},
                {"Drag polar", "CD", "CL", [](const StudyPoint& p) { return p.cd; }, [](const StudyPoint& p) { return p.cl; }},
                {"Glide ratio", "CL", "L/D", [](const StudyPoint& p) { return p.cl; }, [](const StudyPoint& p) { return p.cl / p.cd; }},
                {"Pitching moment", "alpha", "Cm", [](const StudyPoint& p) { return p.state.alpha; }, [](const StudyPoint& p) { return p.cm; }},
                {"Drag force", "speed m/s", "N", [](const StudyPoint& p) { return p.state.speed; }, [](const StudyPoint& p) { return p.drag; }},
                {"Sink rate", "speed m/s", "m/s", [](const StudyPoint& p) { return p.state.speed; }, [](const StudyPoint& p) { return -p.sink(); }},
            };
            ImVec2 s = tile(4, 2);
            for (int i = 0; i < 8; i++) {
                if (i % 4) ImGui::SameLine();
                if (i == 3 || i == 7) {  // of the study that is shown, for each control surface; and where the power goes
                    if (!plot(i == 3 ? "Hinge moments" : "Thrust and power", r.study.vary == Vary::Speed ? "speed m/s" : "alpha", i == 3 ? "N m" : "N, W", s)) continue;
                    std::map<std::string, std::pair<Vec, Vec>> curves;
                    for (auto& k : r.points) {
                        const double x = r.study.vary == Vary::Speed ? k.state.speed : k.state.alpha;
                        auto put = [&](const std::string& n, double y) { curves[n].first.push_back(x), curves[n].second.push_back(y); };
                        if (i == 3)
                            for (auto& h : k.hinges) put(h.control + (h.port ? ", port" : ""), h.moment);
                        else if (k.thrust.norm() > 0) put("thrust N", k.thrust.norm()), put("drag N", k.drag), put("shaft power W", k.shaft_power);
                        else put("drag N", k.drag), put("drag power W", k.drag * k.state.speed);
                    }
                    for (auto& [n, c] : curves) line(n, c.first, c.second);
                    ImPlot::EndPlot();
                    continue;
                }
                const int a = i < 3 ? i : i - 1;
                if (!plot(axes[a].title, axes[a].x, axes[a].y, s, i ? ImPlotFlags_NoLegend : 0)) continue;
                for (int c = 0; auto& q : results) {
                    ImPlot::SetNextLineStyle(ImPlot::GetColormapColor(c++));  // the same colour in every plot
                    Vec x, y;
                    for (auto& k : q.points)
                        if (a < 4 || (k.cl > 0.02 && (q.study.level || q.study.vary == Vary::Speed))) x.push_back(axes[a].fx(k)), y.push_back(axes[a].fy(k));
                    line(q.study.name, x, y, true);
                }
                ImPlot::EndPlot();
            }
            ImGui::EndTabItem();
        }
        if (ImGui::BeginTabItem("Span")) {
            ImGui::SetNextItemWidth(ImGui::GetFontSize() * 20);
            const StudyPoint& p = r.points[size_t(point)];
            ImGui::SliderInt("point", &point, 0, int(r.points.size()) - 1, fmt("alpha %.2f, %.2f m/s", p.state.alpha, p.state.speed).c_str());
            struct Series {
                const char* title;
                double (*f)(const StripResult&);
            };
            static const Series series[] = {{"Lift coefficient and section maximum", [](const StripResult& s) { return s.cl; }},
                                            {"Lift per metre, cl x chord", [](const StripResult& s) { return s.cl * s.chord; }},
                                            {"Section drag", [](const StripResult& s) { return s.cd; }},
                                            {"Effective angle of attack", [](const StripResult& s) { return s.alpha; }}};
            ImVec2 size = tile(2, 2);
            const Plane* pl = nullptr;
            for (auto& q : project.planes)
                if (q.name == r.study.plane) pl = &q;
            for (int i = 0; i < 4; i++) {
                if (i % 2) ImGui::SameLine();
                if (!plot(series[i].title, "y m", "", size)) continue;
                for (int w = 0; w < int(p.wing_force.size()); w++) {
                    std::vector<std::array<double, 3>> v;
                    for (auto& s : p.strips)
                        if (s.wing == w) v.push_back({s.port ? -s.y : s.y, series[i].f(s), s.cl_max});
                    std::sort(v.begin(), v.end());
                    Vec x, y, m;
                    for (auto& k : v) x.push_back(k[0]), y.push_back(k[1]), m.push_back(k[2]);
                    line(pl && size_t(w) < pl->wings.size() ? pl->wings[size_t(w)].name : fmt("wing %d", w + 1), x, y);
                    if (!i && w == 0 && r.study.aero.viscous) line("section maximum", x, m);
                }
                ImPlot::EndPlot();
            }
            ImGui::EndTabItem();
        }
        if (std::ranges::any_of(r.points, [](auto& k) { return k.bent != nullptr; }) && ImGui::BeginTabItem("Loaded shape", nullptr, front("Loaded shape"))) {
            ImGui::SetNextItemWidth(ImGui::GetFontSize() * 20);
            const StudyPoint& p = r.points[size_t(point)];
            ImGui::SliderInt("point", &point, 0, int(r.points.size()) - 1, fmt("alpha %.2f, %.2f m/s", p.state.alpha, p.state.speed).c_str());
            if (p.divergence > 0) ImGui::Text("the wings would diverge near %.4g m/s", p.divergence);
            ImVec2 size = tile(2, 1);
            for (int i = 0; i < 2 && p.bent; i++) {
                if (i) ImGui::SameLine();
                if (!plot(i ? "Twist by the loads" : "Movement by the loads", "y m", i ? "deg, nose up" : "m, upwards", size)) continue;
                for (auto& w : p.bent->wings) {
                    if (!w.flexible()) continue;
                    Vec x, y;
                    for (bool port : {true, false}) {
                        const Bend& b = w.bend[port];
                        for (size_t k = 0; k < b.y.size(); k++) {
                            const size_t q = port ? b.y.size() - 1 - k : k;
                            x.push_back(port ? -b.y[q] : b.y[q]), y.push_back(i ? b.turn[q].y / rad : b.move[q].z);
                        }
                    }
                    line(w.name, x, y);
                }
                ImPlot::EndPlot();
            }
            ImGui::EndTabItem();
        }
        if (ImGui::BeginTabItem("Flight", nullptr, front("Flight"))) {
            flight_tab(r);
            ImGui::EndTabItem();
        }
        if (r.study.stability && ImGui::BeginTabItem("Stability")) {
            ImGui::SetNextItemWidth(ImGui::GetFontSize() * 20);
            const StudyPoint& p = r.points[size_t(point)];
            ImGui::SliderInt("point", &point, 0, int(r.points.size()) - 1, fmt("alpha %.2f, %.2f m/s", p.state.alpha, p.state.speed).c_str());
            if (p.stability) {
                const Stability& s = *p.stability;
                ImGui::Text("neutral point %.4f m   static margin %.1f %%", s.neutral_point, 100 * s.static_margin);
                if (ImGui::BeginTable("modes", 5, ImGuiTableFlags_RowBg | ImGuiTableFlags_Borders, {ImGui::GetFontSize() * 40, 0})) {
                    for (auto h : {"mode", "eigenvalue 1/s", "frequency Hz", "damping", "time to half or double"}) ImGui::TableSetupColumn(h);
                    ImGui::TableHeadersRow();
                    for (auto& m : s.modes) {
                        const bool wave = m.value.imag() > 0;
                        ImGui::TableNextColumn(), ImGui::TextUnformatted(m.name.c_str());
                        ImGui::TableNextColumn(), wave ? ImGui::Text("%.3f +- %.3f i", m.value.real(), m.value.imag()) : ImGui::Text("%.4f", m.value.real());
                        ImGui::TableNextColumn(), wave ? ImGui::Text("%.3f", m.frequency()) : ImGui::TextUnformatted("");
                        ImGui::TableNextColumn(), wave ? ImGui::Text("%.3f", m.damping()) : ImGui::TextUnformatted("");
                        double t = m.time_to_half();
                        ImGui::TableNextColumn(), ImGui::Text("%s in %.2f s", t > 0 ? "halves" : "doubles", std::abs(t));
                    }
                    ImGui::EndTable();
                }
                if (!s.inputs.empty()) {
                    if (!s.inputs.contains(respond)) respond = s.inputs.contains("elevator") ? "elevator" : s.inputs.begin()->first;
                    choose("one degree for half a second", respond, s.inputs, [&](auto& c) { return ImGui::Selectable(c.first.c_str()) && (respond = c.first, true); });
                    auto h = response(s, respond, 1, 0.5, 8);
                    ImVec2 size = tile(2, 1);
                    static const char* names[] = {"speed m/s", "alpha deg", "q deg/s", "theta deg", "beta deg", "p deg/s", "r deg/s", "phi deg"};
                    for (int half = 0; half < 2; half++) {
                        if (half) ImGui::SameLine();
                        if (!plot(half ? "Lateral" : "Longitudinal", "s", "", size)) continue;
                        for (size_t k = 0; k < 4; k++) {
                            Vec y;
                            for (auto& x : h.x) y.push_back(x[size_t(half) * 4 + k]);
                            line(names[size_t(half) * 4 + k], h.t, y);
                        }
                        ImPlot::EndPlot();
                    }
                }
            }
            ImGui::EndTabItem();
        }
        if (ImGui::BeginTabItem("Table")) {
            ImGui::TextUnformatted(r.summary().c_str());
            std::vector<std::string> lines = split(r.csv(), "\n"), heads = split(lines[0], ",");
            if (ImGui::BeginTable("t", int(heads.size()), ImGuiTableFlags_RowBg | ImGuiTableFlags_Borders | ImGuiTableFlags_ScrollX | ImGuiTableFlags_ScrollY)) {
                for (auto& h : heads) ImGui::TableSetupColumn(h.c_str());
                ImGui::TableHeadersRow();
                for (size_t i = 1; i < lines.size(); i++)
                    for (auto& c : split(lines[i], ",")) ImGui::TableNextColumn(), ImGui::TextUnformatted(c.c_str());
                ImGui::EndTable();
            }
            ImGui::EndTabItem();
        }
        ImGui::EndTabBar();
    }
}

void Studio::studies() {
    ImGui::BeginChild("list", {ImGui::GetFontSize() * 22, 0}, ImGuiChildFlags_Borders);
    for (size_t i = 0; i < project.studies.size(); i++) {
        ImGui::PushID(int(i));
        if (ImGui::Selectable(project.studies[i].name.c_str(), study == i)) study = i;
        ImGui::PopID();
    }
    if (ImGui::Button("New")) {
        Study s;
        s.name = fmt("Study %d", int(project.studies.size() + 1)), s.plane = project.planes.empty() ? "" : project.planes[plane].name;
        project.studies.push_back(s), study = project.studies.size() - 1;
    }
    if (project.studies.empty()) return ImGui::EndChild();
    study = std::min(study, project.studies.size() - 1);
    ImGui::SameLine();
    if (ImGui::Button("Copy")) project.studies.push_back(project.studies[study]), project.studies.back().name += " copy", study = project.studies.size() - 1;
    ImGui::SameLine();
    if (ImGui::Button("Delete")) {
        project.studies.erase(project.studies.begin() + long(study)), study = 0;
        if (project.studies.empty()) return ImGui::EndChild();
    }
    Study& s = project.studies[study];
    ImGui::PushID(int(study) + 500);
    ImGui::SeparatorText("Setup");
    text("name", s.name);
    choose("aircraft", s.plane, project.planes, [&](auto& p) { return ImGui::Selectable(p.name.c_str()) && (s.plane = p.name, true); });
    std::vector<std::string> controls;
    for (auto& p : project.planes)
        if (p.name == s.plane) controls = p.controls();
    int vary = int(s.vary);
    ImGui::SetNextItemWidth(ImGui::GetFontSize() * 10);
    if (ImGui::Combo("varied", &vary, "angle of attack\0sideslip\0speed\0control\0")) {
        s.vary = Vary(vary);
        s.values = s.vary == Vary::Alpha ? range(-4, 14, 1) : s.vary == Vary::Beta ? range(-10, 10, 2) : s.vary == Vary::Speed ? range(8, 24, 1) : range(-15, 15, 5);
        if (s.vary == Vary::Control && s.control.empty() && !controls.empty()) s.control = controls[0];
    }
    if (s.vary == Vary::Control) choose("control", s.control, controls, [&](auto& c) { return ImGui::Selectable(c.c_str()) && (s.control = c, true); });
    double a = s.values.empty() ? 0 : s.values.front(), b = s.values.empty() ? 0 : s.values.back(), d = s.values.size() > 1 ? s.values[1] - s.values[0] : 1;
    bool changed = number("from", a, "%.4g", 50);
    ImGui::SameLine(), changed |= number("to", b, "%.4g", 50), ImGui::SameLine(), changed |= number("step", d, "%.4g", 50);
    if (changed) attempt([&] { s.values = range(a, b, d); });
    if (s.vary != Vary::Speed && !(s.level && s.vary == Vary::Alpha)) number("speed m/s", s.state.speed);
    if (s.vary != Vary::Alpha && !s.level) number("angle of attack", s.state.alpha);
    if (s.vary != Vary::Beta) number("sideslip", s.state.beta);
    ImGui::Checkbox("level flight: lift carries the weight", &s.level);
    choose("trimmed by", s.trim.empty() ? "nothing" : s.trim, controls, [&](auto& c) {
        if (&c == &controls[0] && ImGui::Selectable("nothing")) return s.trim.clear(), true;
        return ImGui::Selectable(c.c_str()) && (s.trim = c, true);
    });
    ImGui::Checkbox("stability and flight modes", &s.stability);
    ImGui::Checkbox("the throttle makes thrust equal to drag", &s.power);
    if (!s.power) number("throttle", s.state.throttle, "%.3g", 50), ImGui::SetItemTooltip("share of the propellers' rpm, or of a thrust that is given");
    for (auto& c : controls)
        if (c != s.trim && !(s.vary == Vary::Control && c == s.control)) {
            double v = s.state.controls.contains(c) ? s.state.controls[c] : 0;
            if (number((c + " deg").c_str(), v)) v ? void(s.state.controls[c] = v) : void(s.state.controls.erase(c));
        }
    ImGui::SeparatorText("Air and model");
    number("altitude m", s.altitude), number("height above ground m", s.aero.height);
    ImGui::SetItemTooltip("of the centre of gravity; 0: away from the ground");
    ImGui::Checkbox("viscous (section polars)", &s.aero.viscous);
    ImGui::Checkbox("panels on the real surface", &s.aero.surface);
    ImGui::SetItemTooltip("slower than the vortex lattice; includes the thickness of wings and bodies");
    if (s.aero.surface) {
        double gap = 100 * s.aero.seal;
        if (number("close gaps up to, % of the chord", gap, "%.3g", 50)) s.aero.seal = std::clamp(gap / 100, 0.0, 0.3);
        ImGui::SetItemTooltip("a wing or fin that ends this close to a body or another wing is extended until it meets it");
    }
    number("section technology for shock drag", s.aero.technology, "%.3g", 50);
    ImGui::SetItemTooltip("Korn's factor: 0.87 for NACA 6-series, 0.90 usual, 0.95 supercritical; 0 leaves shock drag out");
    number("Ncrit", s.aero.ncrit), number("extra drag area m2", s.aero.extra_cda), number("mass kg (0: from the parts)", s.mass);
    ImGui::SetNextItemWidth(ImGui::GetFontSize() * 6);
    ImGui::InputInt("strips per side", &s.aero.strips), s.aero.strips = std::clamp(s.aero.strips, 3, 100);
    ImGui::PopID();
    ImGui::BeginDisabled(job.busy());
    if (ImGui::Button("Run")) attempt([&] {
        for (auto& c : s.state.controls)
            if (std::find(controls.begin(), controls.end(), c.first) == controls.end()) throw Error("the aircraft has no control '" + c.first + "'");
        std::string foils;
        for (auto& [n, f] : project.foils) foils += n + f.dat();
        if (foils != tables_key) tables = std::make_shared<SectionTables>(), tables_key = foils;
        job.start(s.name, [this, pl = project.plane(s.plane), f = project.foils, s, t = tables](const Progress& g) -> std::function<void()> {
            auto r = std::make_shared<StudyResult>(run_study(pl, f, s, g, t));
            return [this, r] {
                std::erase_if(results, [&](auto& q) { return q.study.name == r->study.name; });
                results.push_back(std::move(*r));
            };
        });
    });
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Clear results")) results.clear();
    auto found = std::find_if(results.begin(), results.end(), [&](auto& r) { return r.study.name == s.name; });
    if (found != results.end() && ImGui::Button("Export table"))
        if (auto f = file_dialog(true, "Table\0*.csv\0\0"); !f.empty()) attempt([&] { write_file(f, found->csv()); });
    ImGui::EndChild();
    ImGui::SameLine();
    ImGui::BeginChild("results");
    if (found != results.end()) study_results(*found);
    else ImGui::TextDisabled("Run the study to see its results.");
    ImGui::EndChild();
}

// ---- window ----------------------------------------------------------------------------------------------------------

void Studio::menu() {
    ImGuiIO& io = ImGui::GetIO();
    auto key = [&](ImGuiKey k) { return io.KeyCtrl && ImGui::IsKeyPressed(k, false); };
    bool open_ = key(ImGuiKey_O), save_ = key(ImGuiKey_S);
    if (!ImGui::IsAnyItemActive()) {
        if (key(ImGuiKey_Z)) travel(io.KeyShift ? 1 : -1);
        if (key(ImGuiKey_Y)) travel(1);
    }
    if (ImGui::BeginMainMenuBar()) {
        if (ImGui::BeginMenu("File")) {
            if (ImGui::MenuItem("New")) guard([this] { project = Project::starter(), path.clear(), reset(); });
            open_ |= ImGui::MenuItem("Open...", "Ctrl+O"), save_ |= ImGui::MenuItem("Save", "Ctrl+S");
            if (ImGui::MenuItem("Save as...")) save(true);
            if (ImGui::BeginMenu("Export aircraft", !project.planes.empty())) {
                if (ImGui::MenuItem("AVL input"))
                    if (auto f = file_dialog(true, "AVL input\0*.avl\0\0"); !f.empty()) attempt([&] { write_file(f, project.planes[plane].avl(project.foils)); });
                if (ImGui::MenuItem("STL surface"))
                    if (auto f = file_dialog(true, "STL surface\0*.stl\0\0"); !f.empty()) attempt([&] { write_file(f, project.planes[plane].stl(project.foils)); });
                ImGui::EndMenu();
            }
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("Edit")) {
            if (ImGui::MenuItem("Undo", "Ctrl+Z", false, now > 0)) travel(-1);
            if (ImGui::MenuItem("Redo", "Ctrl+Y", false, now + 1 < history.size())) travel(1);
            ImGui::EndMenu();
        }
        ImGui::TextDisabled("  %s%s", path.empty() ? "unsaved project" : path.c_str(), dirty() ? " *" : "");
        if (job.busy()) {
            ImGui::SameLine(ImGui::GetWindowWidth() - ImGui::GetFontSize() * 30);
            ImGui::ProgressBar(float(job.progress.fraction()), {ImGui::GetFontSize() * 22, 0}, (job.title + "  " + job.progress.stage()).c_str());
            if (ImGui::SmallButton("Cancel")) job.progress.cancel();
        } else if (!notes.empty()) ImGui::TextDisabled("   %s", notes.c_str());
        ImGui::EndMainMenuBar();
    }
    if (open_)
        if (auto f = file_dialog(false, "Projects and planes\0*.foiley;*.xfl;*.fl5;*.xml\0All files\0*.*\0\0"); !f.empty()) open(f);
    if (save_) save(false);
}

void Studio::frame() {
    if (std::string m = job.poll(notes); !m.empty() && m != "cancelled") message = m;
    menu();
    const ImGuiViewport* v = ImGui::GetMainViewport();
    ImGui::SetNextWindowPos(v->WorkPos), ImGui::SetNextWindowSize(v->WorkSize);
    ImGui::Begin("main", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoSavedSettings);
    if (ImGui::BeginTabBar("tabs")) {
        const std::pair<const char*, void (Studio::*)()> pages[] = {{"Airfoils", &Studio::airfoils}, {"Polars", &Studio::polar_tab}, {"Aircraft", &Studio::aircraft}, {"Studies", &Studio::studies}};
        for (int i = 0; i < 4; i++)
            if (ImGui::BeginTabItem(pages[i].first, nullptr, select_tab == i ? ImGuiTabItemFlags_SetSelected : 0)) {
                tab = i;
                (this->*pages[i].second)();
                ImGui::EndTabItem();
            }
        select_tab = -1;
        ImGui::EndTabBar();
    }
    ImGui::End();
    if (!message.empty()) ImGui::OpenPopup("Message");
    ImGui::SetNextWindowPos(v->GetCenter(), ImGuiCond_Appearing, {0.5f, 0.5f});
    if (ImGui::BeginPopupModal("Message", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::PushTextWrapPos(ImGui::GetFontSize() * 35), ImGui::TextUnformatted(message.c_str()), ImGui::PopTextWrapPos();
        if (ImGui::Button("OK") || ImGui::IsKeyPressed(ImGuiKey_Escape) || ImGui::IsKeyPressed(ImGuiKey_Enter)) message.clear(), ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
    }
    if (pending) ImGui::OpenPopup("Unsaved changes");
    ImGui::SetNextWindowPos(v->GetCenter(), ImGuiCond_Appearing, {0.5f, 0.5f});
    if (ImGui::BeginPopupModal("Unsaved changes", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::TextUnformatted(path.empty() ? "Save the changes to this project?" : ("Save the changes to " + path + "?").c_str());
        const bool keep = ImGui::Button("Save"), drop = (ImGui::SameLine(), ImGui::Button("Don't save"));
        ImGui::SameLine();
        const bool back = ImGui::Button("Cancel") || ImGui::IsKeyPressed(ImGuiKey_Escape);
        if (keep || drop || back) {
            auto f = std::exchange(pending, nullptr);
            ImGui::CloseCurrentPopup();
            if ((keep && save(false)) || drop) f();
        }
        ImGui::EndPopup();
    }
    if (!found.empty() && !pending) ImGui::OpenPopup("Recover");
    ImGui::SetNextWindowPos(v->GetCenter(), ImGuiCond_Appearing, {0.5f, 0.5f});
    if (ImGui::BeginPopupModal("Recover", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::TextUnformatted("Foiley was closed with unsaved work. Open the copy?");
        if (ImGui::Button("Open it")) ImGui::CloseCurrentPopup(), recover();
        ImGui::SameLine();
        if (ImGui::Button("Delete it")) ImGui::CloseCurrentPopup(), recovery::remove(found), found.clear();
        ImGui::SameLine();
        if (ImGui::Button("Ask again next time")) ImGui::CloseCurrentPopup(), found.clear();
        ImGui::EndPopup();
    }
    track_edits();
    copy_unsaved(ImGui::GetTime());
}

void look(float scale) {
    ImGui::StyleColorsDark(), ImPlot::StyleColorsAuto();
    ImGuiStyle& s = ImGui::GetStyle();
    s.WindowRounding = 0, s.ChildRounding = s.FrameRounding = s.PopupRounding = s.TabRounding = 4, s.FramePadding = {8, 4}, s.ItemSpacing = {8, 6};
    auto set = [&](ImGuiCol c, unsigned rgb, float a = 1) { s.Colors[c] = {float(rgb >> 16 & 255) / 255, float(rgb >> 8 & 255) / 255, float(rgb & 255) / 255, a}; };
    set(ImGuiCol_WindowBg, 0x15181D), set(ImGuiCol_ChildBg, 0x1A1E24), set(ImGuiCol_PopupBg, 0x1E232A), set(ImGuiCol_MenuBarBg, 0x1A1E24), set(ImGuiCol_Border, 0x2C333D);
    set(ImGuiCol_FrameBg, 0x252B34), set(ImGuiCol_FrameBgHovered, 0x303845), set(ImGuiCol_FrameBgActive, 0x384252);
    set(ImGuiCol_Button, 0x2B5C8A), set(ImGuiCol_ButtonHovered, 0x3671A8), set(ImGuiCol_ButtonActive, 0x244E75);
    set(ImGuiCol_Header, 0x2B5C8A, 0.6f), set(ImGuiCol_HeaderHovered, 0x3671A8, 0.7f), set(ImGuiCol_HeaderActive, 0x3671A8);
    set(ImGuiCol_Tab, 0x1E232A), set(ImGuiCol_TabHovered, 0x3671A8), set(ImGuiCol_TabSelected, 0x2B5C8A), set(ImGuiCol_CheckMark, 0x7FC1F5), set(ImGuiCol_SliderGrab, 0x5AA0DC), set(ImGuiCol_SliderGrabActive, 0x7FC1F5);
    set(ImGuiCol_TableHeaderBg, 0x252B34), set(ImGuiCol_TableRowBgAlt, 0xFFFFFF, 0.03f), set(ImGuiCol_PlotHistogram, 0x3671A8);
    ImPlot::GetStyle().LineWeight = 1.8f, ImPlot::GetStyle().UseLocalTime = false;
    s.ScaleAllSizes(scale);
    for (auto f : {"C:/Windows/Fonts/segoeui.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/TTF/DejaVuSans.ttf", "/System/Library/Fonts/Helvetica.ttc"})
        if (std::error_code e; std::filesystem::exists(f, e) && ImGui::GetIO().Fonts->AddFontFromFileTTF(f, std::round(16 * scale))) return;
}

/// Writes the window's picture as a BMP file (for documentation and checks).
void screenshot(const std::string& file, int w, int h) {
    const size_t row = (size_t(w) * 3 + 3) / 4 * 4;
    std::string s(54 + row * size_t(h), '\0');
    gl<void>("glPixelStorei", GLenum(GL_PACK_ALIGNMENT), GLint(4));
    gl<void>("glReadPixels", GLint(0), GLint(0), GLsizei(w), GLsizei(h), GLenum(0x80E0) /* BGR */, GLenum(GL_UNSIGNED_BYTE), static_cast<void*>(&s[54]));
    auto put = [&](size_t at, uint32_t v, int n) { std::memcpy(&s[at], &v, size_t(n)); };
    s[0] = 'B', s[1] = 'M', put(2, uint32_t(s.size()), 4), put(10, 54, 4), put(14, 40, 4), put(18, uint32_t(w), 4), put(22, uint32_t(h), 4), put(26, 1, 2), put(28, 24, 2);
    write_file(file, s);
}

}  // namespace

/// `shot` renders the page `page`, after running what it can run, into a picture file and returns.
int studio(const std::string& file, const std::string& shot, int page) {
    glfwSetErrorCallback([](int, const char* m) { std::fprintf(stderr, "window: %s\n", m); });
    if (!glfwInit()) throw Error("no display is available for the desktop application");
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3), glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 2);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE), glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
    glfwWindowHint(GLFW_SAMPLES, 4), glfwWindowHint(GLFW_SCALE_TO_MONITOR, shot.empty()), glfwWindowHint(GLFW_VISIBLE, shot.empty());
    GLFWwindow* window = glfwCreateWindow(1500, 900, "Foiley Studio", nullptr, nullptr);
    if (!window) throw Error("the desktop application needs OpenGL 3.2");
    glfwMakeContextCurrent(window), glfwSwapInterval(1);
    ImGui::CreateContext(), ImPlot::CreateContext();
    ImGui::GetIO().IniFilename = nullptr;
    float scale = 1;
    if (shot.empty()) glfwGetWindowContentScale(window, &scale, nullptr);
    look(scale);
    {
        Studio s;
        if (!file.empty()) s.open(file);
        if (shot.empty()) s.found = recovery::left_over();
        glfwSetWindowUserPointer(window, &s);
        glfwSetDropCallback(window, [](GLFWwindow* w, int n, const char** f) {
            for (int i = 0; i < n; i++) static_cast<Studio*>(glfwGetWindowUserPointer(w))->open(f[i]);
        });
        ImGui_ImplGlfw_InitForOpenGL(window, true), ImGui_ImplOpenGL3_Init("#version 150");
        if (!shot.empty()) {
            s.select_tab = page == 4 ? 2 : std::min(page, 3), s.view_skin = page == 4;  // 4: the aircraft with pressures; 5: a flight; 6: bent wings
            if (page == 1)
                for (double re : {2e5, 5e5}) {
                    PolarSettings p;
                    p.flow.re = re, p.values = range(-6, 16, 0.5), s.polars.push_back(run_polar(s.project.foils.begin()->second, p));
                }
            if (page == 5) s.show = "Flight";
            if (page == 6) s.show = "Loaded shape";
            if (page == 5 && !s.project.studies.empty()) {
                Study q = s.project.studies[0];
                q.vary = Vary::Speed, q.values = {14}, q.level = true, q.trim = "elevator", q.power = !s.project.plane(q.plane).propellers.empty();
                s.flight = run_flight(s.project.plane(q.plane), s.project.foils, q, s.fly_inputs, 8), s.fly_speed = 14;
            }
            if (page == 3 || page > 4)
                for (auto& q : s.project.studies) s.results.push_back(run_study(s.project.plane(q.plane), s.project.foils, q));
        }
        for (int n = 0;; n++) {
            if (glfwWindowShouldClose(window)) {
                glfwSetWindowShouldClose(window, GLFW_FALSE);
                s.guard([&s] { s.closing = true; });
            }
            if (s.closing) break;
            if (!shot.empty()) glfwPollEvents();
            else glfwWaitEventsTimeout(s.job.busy() ? 0.1 : 0.5);
            ImGui_ImplOpenGL3_NewFrame(), ImGui_ImplGlfw_NewFrame(), ImGui::NewFrame();
            s.frame();
            ImGui::Render();
            int w, h;
            glfwGetFramebufferSize(window, &w, &h);
            gl<void>("glViewport", GLint(0), GLint(0), GLsizei(w), GLsizei(h)), gl<void>("glClearColor", 0.08f, 0.09f, 0.11f, 1.0f), gl<void>("glClear", GLbitfield(GL_COLOR_BUFFER_BIT));
            ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
            if (!shot.empty() && n == 5) {
                screenshot(shot, w, h);
                if (!s.message.empty()) std::fprintf(stderr, "message: %s\n", s.message.c_str());
                break;
            }
            glfwSwapBuffers(window);
        }
        if (!s.copied.empty()) recovery::remove(recovery::own());
    }
    ImGui_ImplOpenGL3_Shutdown(), ImGui_ImplGlfw_Shutdown();
    ImPlot::DestroyContext(), ImGui::DestroyContext();
    glfwDestroyWindow(window), glfwTerminate();
    return 0;
}
