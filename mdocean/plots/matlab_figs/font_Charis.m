x = [1 2 3];
y = [1 2 3];
%font_path = 'mdocean/plots/non_matlab_figs/mermaid/fonts/CharisSIL-*.ttf';
%java_path = char(java.lang.System.getProperty('java.home'))
%java_font_path = fullfile(java_path, 'lib', 'fonts')
%copyfile(font_path, java_font_path)

fonts_java = java.awt.GraphicsEnvironment.getLocalGraphicsEnvironment().getAvailableFontFamilyNames()

f = figure;
plot(x,y)
xlabel('Q g')
ylabel('$\textrm{y-axis} \frac{y}{1}$','Interpreter','latex')
set(gca,'FontName','Charis SIL')
drawnow;
gca().FontName
save_fig_with_diagnostic(f, 'test_charis')

print(gcf, 'charis.svg', '-dsvg', '-painters');

disp("test_charis.m complete")
