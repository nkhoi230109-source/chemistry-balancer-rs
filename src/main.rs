#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::process::{Command, ExitCode, Stdio};
use std::time::{Duration, Instant};

/// Biến môi trường đánh dấu tiến trình con đang thực sự chạy giao diện.
const CHILD_MARKER: &str = "CHEMISTRY_BALANCER_CHILD";

/// Nếu tiến trình con thoát lỗi trong khoảng thời gian này kể từ lúc khởi động,
/// coi đó là lỗi khởi tạo renderer và thử lại bằng renderer dự phòng.
const STARTUP_WINDOW: Duration = Duration::from_secs(10);

/// Kết quả của một lần chạy giao diện trong tiến trình con.
enum Launch {
    /// Người dùng đóng cửa sổ bình thường.
    Success,
    /// Thoát lỗi. `startup` = true nếu lỗi xảy ra ngay lúc khởi động.
    Exited {
        code: u8,
        startup: bool,
        log: String,
    },
}

fn main() -> ExitCode {
    // Người dùng đã chủ động chọn backend bằng SLINT_BACKEND, hoặc đây là tiến
    // trình con: chạy thẳng, không qua bước thử renderer.
    let user_selected_backend = std::env::var_os("SLINT_BACKEND").is_some_and(|v| !v.is_empty());
    if user_selected_backend || std::env::var_os(CHILD_MARKER).is_some() {
        return run_app();
    }

    // 1) Ưu tiên GPU: renderer femtovg dùng OpenGL.
    match launch("winit-femtovg", true) {
        Launch::Success => ExitCode::SUCCESS,
        Launch::Exited {
            code,
            startup: false,
            ..
        } => ExitCode::from(code),
        Launch::Exited {
            startup: true,
            log: gpu_log,
            ..
        } => {
            // 2) Không tạo được ngữ cảnh OpenGL (máy ảo, thiếu driver...) →
            //    tự động chuyển sang renderer phần mềm (CPU).
            eprintln!(
                "Không khởi tạo được renderer GPU (OpenGL) — tự động chuyển sang renderer CPU."
            );

            match launch("winit-software", false) {
                Launch::Success => ExitCode::SUCCESS,
                Launch::Exited { code, log, .. } => {
                    if !gpu_log.trim().is_empty() {
                        eprintln!("Chi tiết lỗi lần thử GPU:\n{}", gpu_log.trim_end());
                    }
                    if !log.trim().is_empty() {
                        eprintln!("Chi tiết lỗi renderer CPU:\n{}", log.trim_end());
                    }
                    ExitCode::from(code)
                }
            }
        }
    }
}

/// Chạy giao diện thật (trong tiến trình con hoặc khi người dùng chỉ định backend).
fn run_app() -> ExitCode {
    match chemistry_balancer::ui::run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("Lỗi giao diện: {error}");
            ExitCode::FAILURE
        }
    }
}

/// Khởi chạy lại chính chương trình này với renderer chỉ định.
///
/// Khi `capture` = true, log của tiến trình con được giữ kín để không làm người
/// dùng thấy thông báo lỗi OpenGL khi việc chuyển sang CPU thành công.
fn launch(backend: &str, capture: bool) -> Launch {
    let exe = match std::env::current_exe() {
        Ok(path) => path,
        Err(error) => {
            eprintln!("Không xác định được đường dẫn chương trình: {error}");
            return Launch::Exited {
                code: 1,
                startup: true,
                log: String::new(),
            };
        }
    };

    let mut command = Command::new(exe);
    command.env("SLINT_BACKEND", backend).env(CHILD_MARKER, "1");

    if capture {
        command.stdout(Stdio::piped()).stderr(Stdio::piped());
        let started = Instant::now();
        match command.output() {
            Ok(output) => {
                if output.status.success() {
                    Launch::Success
                } else {
                    Launch::Exited {
                        code: output.status.code().unwrap_or(1) as u8,
                        startup: started.elapsed() < STARTUP_WINDOW,
                        log: String::from_utf8_lossy(&output.stderr).into_owned(),
                    }
                }
            }
            Err(error) => {
                eprintln!("Không thể khởi chạy tiến trình giao diện: {error}");
                Launch::Exited {
                    code: 1,
                    startup: true,
                    log: String::new(),
                }
            }
        }
    } else {
        command.stdout(Stdio::inherit()).stderr(Stdio::inherit());
        match command.status() {
            Ok(status) if status.success() => Launch::Success,
            Ok(status) => Launch::Exited {
                code: status.code().unwrap_or(1) as u8,
                startup: false,
                log: String::new(),
            },
            Err(error) => {
                eprintln!("Không thể khởi chạy tiến trình giao diện: {error}");
                Launch::Exited {
                    code: 1,
                    startup: false,
                    log: String::new(),
                }
            }
        }
    }
}
