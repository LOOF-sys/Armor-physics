// ArmorSim: Win32 + Direct3D 11 host.
#include "App.h"
#include "Renderer.h"
#include "imgui.h"
#include "imgui_impl_dx11.h"
#include "imgui_impl_win32.h"
#include <shellapi.h>
#include <chrono>
#include <cstdio>
#include <string>

extern IMGUI_IMPL_API LRESULT ImGui_ImplWin32_WndProcHandler(HWND hWnd, UINT msg, WPARAM wParam, LPARAM lParam);

namespace {
Renderer* g_renderer = nullptr;
App* g_app = nullptr;
bool g_minimized = false;

LRESULT CALLBACK WndProc(HWND hwnd, UINT msg, WPARAM wParam, LPARAM lParam) {
    if (ImGui_ImplWin32_WndProcHandler(hwnd, msg, wParam, lParam)) return true;
    switch (msg) {
    case WM_SIZE:
        g_minimized = wParam == SIZE_MINIMIZED;
        if (g_renderer && !g_minimized) g_renderer->resize(LOWORD(lParam), HIWORD(lParam));
        return 0;
    case WM_DPICHANGED: {
        const RECT* r = reinterpret_cast<const RECT*>(lParam);
        SetWindowPos(hwnd, nullptr, r->left, r->top, r->right - r->left, r->bottom - r->top, SWP_NOZORDER | SWP_NOACTIVATE);
        if (g_app) g_app->onDpiChanged(HIWORD(wParam) / 96.f);
        return 0;
    }
    case WM_DROPFILES: {
        HDROP drop = reinterpret_cast<HDROP>(wParam);
        wchar_t path[MAX_PATH];
        if (DragQueryFileW(drop, 0, path, MAX_PATH) && g_app) g_app->onFileDropped(path);
        DragFinish(drop);
        return 0;
    }
    case WM_CLOSE:
        if (g_app && !g_app->requestQuit()) return 0;
        break;
    case WM_DESTROY:
        PostQuitMessage(0);
        return 0;
    }
    return DefWindowProcW(hwnd, msg, wParam, lParam);
}
} // namespace

namespace {
Automation parseCommandLine() {
    Automation a;
    int argc = 0;
    LPWSTR* argv = CommandLineToArgvW(GetCommandLineW(), &argc);
    auto narrowArg = [](const wchar_t* w) {
        const int n = WideCharToMultiByte(CP_UTF8, 0, w, -1, nullptr, 0, nullptr, nullptr);
        std::string s(n > 0 ? n - 1 : 0, '\0');
        if (n > 0) WideCharToMultiByte(CP_UTF8, 0, w, -1, s.data(), n, nullptr, nullptr);
        return s;
    };
    for (int i = 1; argv && i < argc; ++i) {
        const std::string k = narrowArg(argv[i]);
        const bool hasNext = i + 1 < argc;
        if (k == "--preset" && hasNext) a.preset = std::atoi(narrowArg(argv[++i]).c_str());
        else if (k == "--run" && hasNext) a.run = narrowArg(argv[++i]);
        else if (k == "--frames" && hasNext) a.frames = std::atoi(narrowArg(argv[++i]).c_str());
        else if (k == "--color" && hasNext) a.colorMode = std::atoi(narrowArg(argv[++i]).c_str());
        else if (k == "--screenshot" && hasNext) a.screenshot = narrowArg(argv[++i]);
        else if (k == "--import" && hasNext) a.importObj = narrowArg(argv[++i]);
        else if (k == "--level" && hasNext) a.level = std::atoi(narrowArg(argv[++i]).c_str());
        else if (k == "--duration-us" && hasNext) a.durationUs = std::atof(narrowArg(argv[++i]).c_str());
        else if (k == "--replay-frames" && hasNext) a.replayFrames = std::atoi(narrowArg(argv[++i]).c_str());
        else if (k == "--replay-frame" && hasNext) a.showReplayFrame = std::atoi(narrowArg(argv[++i]).c_str());
        else if (k == "--spawn" && hasNext) a.spawn = narrowArg(argv[++i]);
        else if (k == "--standalone") a.spawnStandalone = true;
        else if (k == "--library") a.showLibrary = true;
        else if (k == "--advanced") a.advanced = 1;
        else if (k == "--legacy") a.advanced = 0;
        else if (k == "--air") a.air = true;
        else if (k == "--circuitry") a.circuitry = true;
        else if (k == "--cross-section") a.crossSection = true;
    }
    if (argv) LocalFree(argv);
    return a;
}
} // namespace

int WINAPI wWinMain(HINSTANCE hInstance, HINSTANCE, PWSTR, int nCmdShow) {
    SetProcessDpiAwarenessContext(DPI_AWARENESS_CONTEXT_PER_MONITOR_AWARE_V2);
    WNDCLASSEXW wc{sizeof(wc)};
    wc.style = CS_CLASSDC;
    wc.lpfnWndProc = WndProc;
    wc.hInstance = hInstance;
    wc.hCursor = LoadCursor(nullptr, IDC_ARROW);
    wc.hIcon = LoadIcon(nullptr, IDI_APPLICATION);
    wc.lpszClassName = L"ArmorSimWindow";
    RegisterClassExW(&wc);

    const UINT dpi = GetDpiForSystem();
    const float scale = dpi / 96.f;
    HWND hwnd = CreateWindowExW(0, wc.lpszClassName, L"ArmorSim - particle physics sandbox", WS_OVERLAPPEDWINDOW,
                                CW_USEDEFAULT, CW_USEDEFAULT, int(1600 * scale), int(940 * scale), nullptr, nullptr,
                                hInstance, nullptr);
    DragAcceptFiles(hwnd, TRUE);

    Renderer renderer;
    std::string err;
    if (!renderer.init(hwnd, err)) {
        MessageBoxA(hwnd, ("Direct3D 11 initialisation failed:\n" + err).c_str(), "ArmorSim", MB_ICONERROR);
        return 1;
    }
    g_renderer = &renderer;

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;
    io.IniFilename = "armorsim_layout.ini";
    ImGui_ImplWin32_Init(hwnd);
    ImGui_ImplDX11_Init(renderer.device(), renderer.context());

    App app;
    g_app = &app;
    const float dpiScale = GetDpiForWindow(hwnd) / 96.f;
    if (!app.init(hwnd, &renderer, dpiScale, err)) {
        MessageBoxA(hwnd, err.c_str(), "ArmorSim", MB_ICONERROR);
        return 1;
    }
    ShowWindow(hwnd, nCmdShow);
    UpdateWindow(hwnd);
    app.setAutomation(parseCommandLine());

    auto last = std::chrono::steady_clock::now();
    bool running = true;
    while (running) {
        MSG msg;
        while (PeekMessageW(&msg, nullptr, 0, 0, PM_REMOVE)) {
            TranslateMessage(&msg);
            DispatchMessageW(&msg);
            if (msg.message == WM_QUIT) running = false;
        }
        if (!running) break;
        if (g_minimized) { Sleep(30); continue; }
        const auto now = std::chrono::steady_clock::now();
        const float dt = std::chrono::duration<float>(now - last).count();
        last = now;

        ImGui_ImplDX11_NewFrame();
        ImGui_ImplWin32_NewFrame();
        ImGui::NewFrame();
        app.frame(dt);
        ImGui::Render();
        renderer.bindBackBuffer();
        ImGui_ImplDX11_RenderDrawData(ImGui::GetDrawData());
        if (app.captureRequested()) {
            std::vector<uint8_t> px;
            uint32_t w = 0, h = 0;
            renderer.captureBackBuffer(px, w, h); // on failure px stays empty and saving reports it
            if (app.saveCapture(px, w, h)) PostMessageW(hwnd, WM_CLOSE, 0, 0);
        }
        renderer.present(app.vsync());
    }

    app.shutdown();
    g_app = nullptr;
    ImGui_ImplDX11_Shutdown();
    ImGui_ImplWin32_Shutdown();
    ImGui::DestroyContext();
    g_renderer = nullptr;
    renderer.shutdown();
    DestroyWindow(hwnd);
    UnregisterClassW(wc.lpszClassName, hInstance);
    return 0;
}
