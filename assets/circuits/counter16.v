// 16-bit up/down counter with synchronous reset, load and enable (RTL).
module counter16 (
    input             clk,
    input             rst,
    input             en,
    input             up,
    input             load,
    input      [15:0] din,
    output reg [15:0] count,
    output            zero,
    output            wrap
);
  assign zero = (count == 16'd0);
  assign wrap = en & (up ? (count == 16'hFFFF) : (count == 16'd0));
  always @(posedge clk) begin
    if (rst)
      count <= 16'd0;
    else if (load)
      count <= din;
    else if (en)
      count <= up ? count + 16'd1 : count - 16'd1;
  end
endmodule
