// Eight 16x16 MAC lanes plus a reduction adder tree (~20k cells): a stress test
// for placement, routing and the layout viewer.
module mac16_lane (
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

module mac_array8 (
    input              clk,
    input              rst,
    input              en,
    input      [127:0] a,
    input      [127:0] b,
    output reg [42:0]  total
);
  wire [39:0] s0, s1, s2, s3, s4, s5, s6, s7;
  mac16_lane l0 (.clk(clk), .rst(rst), .en(en), .a(a[15:0]),    .b(b[15:0]),    .acc(s0));
  mac16_lane l1 (.clk(clk), .rst(rst), .en(en), .a(a[31:16]),   .b(b[31:16]),   .acc(s1));
  mac16_lane l2 (.clk(clk), .rst(rst), .en(en), .a(a[47:32]),   .b(b[47:32]),   .acc(s2));
  mac16_lane l3 (.clk(clk), .rst(rst), .en(en), .a(a[63:48]),   .b(b[63:48]),   .acc(s3));
  mac16_lane l4 (.clk(clk), .rst(rst), .en(en), .a(a[79:64]),   .b(b[79:64]),   .acc(s4));
  mac16_lane l5 (.clk(clk), .rst(rst), .en(en), .a(a[95:80]),   .b(b[95:80]),   .acc(s5));
  mac16_lane l6 (.clk(clk), .rst(rst), .en(en), .a(a[111:96]),  .b(b[111:96]),  .acc(s6));
  mac16_lane l7 (.clk(clk), .rst(rst), .en(en), .a(a[127:112]), .b(b[127:112]), .acc(s7));
  reg [41:0] p0, p1;
  always @(posedge clk) begin
    p0 <= (s0 + s1) + (s2 + s3);
    p1 <= (s4 + s5) + (s6 + s7);
    total <= p0 + p1;
  end
endmodule
