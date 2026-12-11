import matplotlib.pyplot as plt
import numpy as np
import os

def create_benchmark_plot():
    # Setup data
    categories = ['GLM, 2M SNPs', 'LMM, 500k SNPs']
    
    # Native C++ tools and their times
    c_tools = ['PLINK 1.9', 'GEMMA']
    c_times = [8.4, 75.0]
    
    # CustomGWAS tools and their times
    custom_tools = ['CustomGWAS\n(Python GLM)', 'CustomGWAS\n(LMM)']
    custom_times = [31.6, 166.0]

    x = np.arange(len(categories))  # the label locations
    width = 0.35  # the width of the bars

    # Create figure and axis
    fig, ax = plt.subplots(figsize=(7, 6))
    
    # Plot bars
    rects1 = ax.bar(x - width/2, c_times, width, label='Native C++ Tools', color='#3498db', edgecolor='black')
    rects2 = ax.bar(x + width/2, custom_times, width, label='CustomGWAS Pipeline', color='#e74c3c', edgecolor='black')

    # Add labels, title, and custom x-axis tick labels
    ax.set_ylabel('Execution Time (seconds)', fontsize=12, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(categories, fontsize=12, fontweight='bold')
    
    # Move legend to top left
    ax.legend(loc='upper left', fontsize=11, framealpha=0.9)

    # Function to attach a text label above each bar
    def autolabel(rects, tools, times):
        for i, rect in enumerate(rects):
            height = rect.get_height()
            ax.annotate(f'{tools[i]}\n{times[i]} s',
                        xy=(rect.get_x() + rect.get_width() / 2, height),
                        xytext=(0, 6),  # 6 points vertical offset
                        textcoords="offset points",
                        ha='center', va='bottom', fontsize=10.5)

    autolabel(rects1, c_tools, c_times)
    autolabel(rects2, custom_tools, custom_times)

    # Formatting aesthetics
    ax.set_axisbelow(True)
    ax.yaxis.grid(color='gray', linestyle='dashed', alpha=0.3)
    
    # Increase y-limit slightly to accommodate the text labels
    ax.set_ylim(0, max(custom_times) * 1.25)
    
    # Remove top and right spines for a cleaner look
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    fig.tight_layout()

    # Save the plot
    output_path = 'benchmark_runtimes.png'
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    print(f"Plot successfully saved to: {os.path.abspath(output_path)}")
    plt.close()

if __name__ == "__main__":
    create_benchmark_plot()
