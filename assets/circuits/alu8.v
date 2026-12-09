// 8-bit ALU with registered operands and result (RTL with case and parameters).
module alu8 #(parameter W = 8) (
    input              clk,
    input      [W-1:0] a,
    input      [W-1:0] b,
    input      [2:0]   op,
    output reg [W-1:0] y,
    output reg         carry,
    output reg         zero
);
  localparam ADD = 3'd0, SUB = 3'd1, AND = 3'd2, OR = 3'd3, XOR = 3'd4, SHL = 3'd5, SHR = 3'd6, SLT = 3'd7;
  reg [W-1:0] ra, rb;
  reg [2:0]   rop;
  reg [W:0]   r;
  always @(*) begin
    case (rop)
      ADD: r = ra + rb;
      SUB: r = {1'b0, ra} - {1'b0, rb};
      AND: r = {1'b0, ra & rb};
      OR:  r = {1'b0, ra | rb};
      XOR: r = {1'b0, ra ^ rb};
      SHL: r = {ra, 1'b0} << rb[2:0];
      SHR: r = {1'b0, ra >> rb[2:0]};
      default: r = {{W{1'b0}}, ra < rb};
    endcase
  end
  always @(posedge clk) begin
    ra <= a;
    rb <= b;
    rop <= op;
    y <= r[W-1:0];
    carry <= r[W];
    zero <= (r[W-1:0] == 0);
  end
endmodule
