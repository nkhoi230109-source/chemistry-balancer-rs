# Cân bằng phương trình hoá học

Ứng dụng đồ hoạ viết bằng **Rust + Slint** giúp nhập phương trình hoá học, xem
trước công thức được trình bày đẹp ngay khi gõ và nhận kết quả cân bằng chính
xác kèm bảng kiểm chứng bảo toàn nguyên tố, điện tích.

## Tính năng

- **Xem trước trực tiếp**: công thức được định dạng Unicode (`H₂O`, `Fe³⁺`,
  `SO₄²⁻`, `CuSO₄·5H₂O`) theo từng ký tự khi đang nhập; khi phương trình hợp lệ
  sẽ hiển thị mũi tên và trạng thái đẹp mắt.
- **Cân bằng chính xác**: số học hữu tỉ (`Rational`) kết hợp khử Gauss–Jordan để
  tìm không gian nghiệm; hệ số luôn là bộ số nguyên dương nhỏ nhất.
- **Hỗ trợ ion, electron và phản ứng oxi hoá – khử**: cân bằng cả nguyên tử lẫn
  tổng điện tích hai vế (`Fe^3+ + e^- -> Fe^2+`,
  `MnO4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H2O`).
- **Phản ứng thuận nghịch** với `⇌` hoặc `<=>`.
- **Ví dụ nhanh**: bấm một chip ví dụ để điền và cân bằng ngay.
- **Bảng kiểm chứng** từng nguyên tố và dòng điện tích (nếu có).
- **Sao chép** phương trình đã cân bằng vào bộ nhớ tạm chỉ với một cú bấm.
- **Thông báo lỗi tiếng Việt** thân thiện kèm gợi ý sửa lỗi.
- **Tăng tốc GPU, tự động dự phòng CPU**: ưu tiên renderer OpenGL (femtovg);
  nếu máy không khởi tạo được OpenGL (máy ảo, thiếu driver…) sẽ tự chuyển sang
  renderer phần mềm mà không cần cấu hình gì thêm.
- **Giao diện sáng/tối theo hệ điều hành**: tự đổi bảng màu (kể cả màu hệ số và
  mũi tên trong công thức) theo thiết lập sáng/tối của hệ thống, cập nhật ngay
  khi hệ thống đổi giao diện.

## Cú pháp nhập

| Ý nghĩa | Cách viết |
| --- | --- |
| Mũi tên phản ứng | `->`, `→`, `=` |
| Phản ứng thuận nghịch | `⇌`, `<=>` |
| Nhóm nguyên tử | `Ca(OH)2`, `[Fe(CN)6]^3-`, `{...}` |
| Trạng thái | `(s)`, `(l)`, `(g)`, `(aq)` đặt sau công thức |
| Điện tích | `Fe^3+`, `SO4^2-`, `Fe³⁺`, `SO₄²⁻` |
| Electron | `e^-` hoặc `e⁻` |
| Tinh thể ngậm nước | `CuSO4·5H2O` (hoặc `*`, `.`) |
| Chỉ số | `H2O` hoặc `H₂O` |

Hệ số người dùng nhập (ví dụ `2H2 + O2`) sẽ được bỏ qua và tính lại; kết quả
luôn là bộ hệ số nguyên dương nhỏ nhất.

## Chạy ứng dụng

```bash
cargo run --release
```

Yêu cầu: Rust (edition 2024) và môi trường đồ hoạ Linux (X11/Wayland), macOS hoặc
Windows. Ứng dụng thử khởi tạo **renderer GPU (femtovg/OpenGL)** trước; nếu
không tạo được ngữ cảnh OpenGL, một tiến trình con khởi động lại bằng
**renderer phần mềm (CPU)** của Slint nên vẫn chạy tốt trong máy ảo, container
hoặc máy không có driver đồ hoạ.

Có thể ép chọn renderer bằng biến môi trường `SLINT_BACKEND` (khi đó bước thử
tự động được bỏ qua), ví dụ:

```bash
SLINT_BACKEND=winit-software cargo run --release   # luôn dùng CPU
SLINT_BACKEND=winit-femtovg cargo run --release    # luôn thử OpenGL
```

Giao diện sáng/tối tự động theo thiết lập của hệ điều hành (qua `Palette.color-scheme`
của Slint).

## Kiến trúc

```
src/
  main.rs                 Khởi chạy GPU trước, tự chuyển sang CPU khi OpenGL lỗi
  lib.rs                  Khai báo module chemistry và ui
  chemistry/
    mod.rs                Xuất các kiểu dùng chung
    elements.rs           Bảng 118 nguyên tố, số hiệu nguyên tử
    rational.rs           Số hữu tỉ chính xác, LCM
    formula.rs            Công thức, trạng thái, điện tích, thành phần nguyên tố
    equation.rs           Phương trình, chất, chiều mũi tên, tập nguyên tố
    parser.rs             Bộ phân tích cú pháp (ASCII/Unicode, nhóm, ion, electron…)
    balance.rs            Khử Gauss–Jordan, không gian nghiệm, kiểm chứng
    display.rs            Định dạng Unicode, Markdown theo chế độ sáng/tối
    error.rs              Lỗi phân tích cú pháp bằng tiếng Việt
  ui/
    mod.rs                Cầu nối Rust <-> Slint: trạng thái, sự kiện, sao chép
ui/
  app.slint               Cửa sổ chính AppWindow (chỉ giữ trạng thái hiển thị)
  theme.slint             Bảng màu sáng/tối theo hệ thống, font Inter nhúng sẵn
  types.slint             Struct dùng chung (BalanceRow)
  components/             Các thành phần giao diện nhỏ, độc lập
    header.slint          Tiêu đề + nhãn tính năng
    input-card.slint      Ô nhập, xem trước trực tiếp, chip ví dụ
    error-banner.slint    Thẻ báo lỗi
    result-card.slint     Phương trình cân bằng + bảng kiểm chứng
    tips-card.slint       Mẹo cú pháp
    primary-button.slint, ghost-button.slint, copy-button.slint,
    example-chip.slint, check-icon.slint
assets/fonts/             Font Inter (giấy phép OFL)
build.rs                  Biên dịch ui/app.slint khi build
```

Luồng xử lý: giao diện Slint chỉ giữ trạng thái hiển thị (`input-text`,
`preview`, `has-result`, `balanced-equation`, `balance-rows`…) và phát sự kiện
(`input-edited`, `submit-requested`, `example-requested`, `copy-requested`…).
Toàn bộ nghiệp vụ nằm trong Rust: `src/ui/mod.rs` gọi lõi `chemistry`, sau đó đẩy
dữ liệu đã định dạng trở lại giao diện.

## Kiểm thử

```bash
cargo test
```

Bộ kiểm thử bao gồm phân tích cú pháp, cân bằng (kể cả ion/electron, hệ vô định,
trường hợp không có nghiệm dương), định dạng hiển thị, tính hợp lệ của Markdown
Slint và các ví dụ nhanh trong giao diện.
