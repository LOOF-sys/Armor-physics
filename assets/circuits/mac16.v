// 16x16 multiply-accumulate with a 40-bit accumulator, two pipeline stages
// (a few thousand cells).
module mac16 (
    input             clk,
    input             rst,
    input             en,
    input      [15:0] a,
    input      [15:0] b,
    output reg [39:0] acc
);
  reg [15:0] ra, rb;
  reg [31:0] prod;
  reg        v1, v2;
  always @(posedge clk) begin
    if (rst) begin
      v1 <= 1'b0; v2 <= 1'b0; acc <= 40'd0;
    end else begin
      ra <= a;
      rb <= b;
      v1 <= en;
      prod <= ra * rb;
      v2 <= v1;
      if (v2) acc <= acc + {8'd0, prod};
    end
  end
endmodule
